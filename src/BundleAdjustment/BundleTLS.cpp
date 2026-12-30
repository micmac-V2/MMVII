#include "BundleAdjustment.h"
#include "MMVII_Interpolators.h"
#include "MMVII_Tpl_Images.h"
#include "MMVII_ZBuffer.h"

namespace MMVII
{

//#define NUMPATCHDEBUG 10
//#define TLSTLSEBUG 10
//#define EXPORTREPROJTLS

cBA_TLS_base::cBA_TLS_base(cPhotogrammetricProject * aPhProj,
                           cMMVII_BundleAdj& aBA, const std::string & aPatScan,
                           double aSigma, const std::vector<std::string> & aInterp) :
    mPhProj     (aPhProj),
    mBA         (aBA),                                 // memorize the bundel adj class itself (access to optimizer)
    mParamInterpol (aInterp),
    mInterp     (cDiffInterpolator1D::AllocFromNames(mParamInterpol)),
    mEq         (nullptr),                             // equation of egalisation Lidar/Phgr
    mSigmaFactor (aSigma),
    mNbUsedPoints (0),
    mNbUsedObs (0),
    mNbUsableObs (0)
{
    //read scans files from directory corresponding to pattern in aPatScan
    tNameSelector aSel =   AllocRegex(aPatScan);
    for (const auto & aPtrCam : mBA.VSCPC())
    {
        cTLS* aPtrScan = dynamic_cast<cTLS*>(aPtrCam);
        if (aPtrScan && aSel.Match(aPtrScan->NameImage()) )
        {
            mBA.AddTLS(aPtrScan);
            StdOut() << "Add TLS scan " << aPtrScan->NameImage() << "\n";
            mVScans.push_back({aPtrScan , {}});
            mIndexesScans[aPtrScan->NameImage()] = mVScans.size()-1;
        }
    }

    MMVII_INTERNAL_ASSERT_User(!mVScans.empty(),
                               eTyUEr::eBadFileSetName,"No TLS found!");

}

cBA_TLS_base::~cBA_TLS_base()
{
    delete mInterp;
}

//---------------------------------------------------

void cBA_TLS_base::CreateZbuffers(cPhotogrammetricProject * aPhProj, const cMMVII_BundleAdj& aBA, bool aOnScans, bool aDebug)
{
    mMapZbuf.clear();
    // clear all patches unvisibility
    for (auto & aScanDataA: mVScans)
    {
        aScanDataA.mLidarRaster->TriangulateRegular(aPhProj->DirVisuAppli(),
                                                    1 + aScanDataA.mLidarRaster->InternalCalib()->F() / 100); // keep equivalent to a 0.01 rad step
        for (auto & aPatch:aScanDataA.mLPatches)
            aPatch.mHiddenOnImage.clear();
    }
    bool aZbufWithDist = false; // zbuffer is in dist or dz?
    std::vector<cSensorCamPC*> aVImages;

    // work on normal images (+ TLS only if aOnScans)
    for (const auto aPtrCam : aBA.VSCPC())
    {
        if (aOnScans || (dynamic_cast<cTLS*>(aPtrCam)==nullptr))
        {
            aVImages.push_back(aPtrCam);
        }
    }

    std::string aVisuDir = aPhProj->DirVisuAppli()+aPhProj->DPOrient().DirIn() + "/";
    CreateDirectories(aVisuDir);
    for (auto & aCam: aVImages)
    {
        int aMarginInsideImage = 1;
        tREAL4 aDistTolerance = 0.2; // for overlapping walls with incorrect pose
        std::string aImName = aCam->NameImage();
        //std::cout<<"Visibility "<<aImName<<"\n";
        // create all z buffers
        for (auto & aScanDataA: mVScans)
        {
            auto &aScanA = aScanDataA.mLidarRaster;
            std::string aIndividualZbufFileName = "ZBuf-" + aScanA->NameImage()+"_on_"+aImName+".tif";

            if (ExistFile(aVisuDir + aIndividualZbufFileName))
            {
                cIm2D<tREAL4> aIndividualZbuf = cIm2D<tREAL4>::FromFile(aVisuDir + aIndividualZbufFileName);
                if (mMapZbuf.count(aImName)==0)
                    mMapZbuf.emplace(aImName, aIndividualZbuf);
                else {
                    // merge zbuffers
                    TransfoInPlace(mMapZbuf.at(aImName).DIm(), aIndividualZbuf.DIm(), [](auto &a, auto &b){ return std::max(a,b);} );
                }
                StdOut() << "Got zbuffer from: " << aVisuDir + aIndividualZbufFileName<<"\n";
                continue;
            }
            cMeshTri3DIterator aTriIt(aScanA->getTriangulation());
            if (aImName == aScanA->NameImage())
                continue;
            //ScopedTimer aTimer("Zbuffer");
            StdOut() << "Create zbuffer: " << aIndividualZbufFileName<<"\n";

            cSIMap_Ground2ImageAndProf aMapCamDepth(aCam);

            cSetVisibility aSetVis(aCam,aMarginInsideImage);

            double Infty =1e20;
            cPt2di aSzPix = aCam->SzPix();
            cBox3dr  aBox(cPt3dr(aMarginInsideImage,aMarginInsideImage,-Infty),
                         cPt3dr(aSzPix.x()-aMarginInsideImage,aSzPix.y()-aMarginInsideImage,Infty));
            cDataBoundedSet<tREAL8,3>  aSetCam(aBox);

            // full resolution zbuffer, to have the same coords as original image
            // TODO: smaller resolution
            cZBuffer aZBuf(aTriIt,aSetVis,aMapCamDepth,aSetCam,
                           1,false,false,nullptr,aCam->PixelDomain().Sz());
            aZBuf.MakeZBuf(eZBufModeIter::ProjInit);
            aZBuf.ZBufIm().DIm().ToFile(aVisuDir + aIndividualZbufFileName);

            if (!aZBuf.IsOk())
            {
                StdOut() << "Warning! Zbuffer "<<aScanA->NameImage()<<" on image " << aImName <<" empty.\n";
                continue;
            }

            if (mMapZbuf.count(aImName)==0)
                mMapZbuf.emplace(aImName, aZBuf.ZBufIm());
            else {
                // merge zbuffers
                TransfoInPlace(mMapZbuf.at(aImName).DIm(), aZBuf.ZBufIm().DIm(), [](auto &a, auto &b){ return std::max(a,b);} );
            }
        }
        if (mMapZbuf.count(aImName)==0)
            return; // nothing more to do, we have no zbuffer info

        if (aDebug && (mMapZbuf.count(aImName)>0))
            mMapZbuf.at(aImName).DIm().ToFile(aPhProj->DirVisuAppli()
                                              +"ZBuf-total_image_"
                                              +aImName+".tif");

        // filter patches using all existing zbuffers
        for (auto & aScanDataA: mVScans)
        {
            //std::cout<<"test patchs of "<<aScanDataA.mLidarRaster->NameImage()<<"\n";
            for (auto & aPatch: aScanDataA.mLPatches)
            {
                const cPt2di & aPtScan = *aPatch.mLPatchesP.begin(); // center is 1st point
                cPt3dr aPtGround = aScanDataA.mLidarRaster->Image2Ground(aPtScan);
                cPt2dr aPtImage = aCam->Ground2Image(aPtGround);
                if (!aPtImage.IsValid())
                    continue;
                cPt3dr aPtCam3D = aCam->Pt_W2L(aPtGround);
                tREAL4 aDistWithTolerance = aZbufWithDist ?
                                            -(Norm2(aPtGround - aCam->Center()) - aDistTolerance) :
                                            -(aPtCam3D.z() - aDistTolerance);
                bool aIsUsablePt = true;

                //std::cout<<"  patch "<<aPatch.mId<<": "<<aPtScan<<" "<<aPtGround<<": in "<<aImName<<" "
                //          <<aPtImage<<": dist "<<Norm2(aPtGround - aCam->Center())
                //           <<" dz "<<aPtCam3D.z()<<"  final with tolerance: "<<aDistWithTolerance<<"\n";

                auto & aZbufIm = mMapZbuf.at(aImName).DIm();
                if (!aZbufIm.InsideBL(aPtImage))
                {
                    //std::cout<<"      out\n";
                    aIsUsablePt = false;

                } else {
                    auto aZbufVal = aZbufIm.GetVBL(aPtImage);
                    //std::cout<<"      zbuffer "<<aZbufVal<<"\n";
                    if ((aZbufVal > -1e9) && (aZbufVal > aDistWithTolerance))
                    {
                        //std::cout<<"      hidden\n";
                        aIsUsablePt = false;
                    }
                }
                //std::cout<<"        visible: "<<aIsUsablePt<<"\n";
                if (!aIsUsablePt)
                    aPatch.mHiddenOnImage.insert(aImName);
            }
        }
    }
}



//----------------------------------------------------------

cBA_TLS_photometry::cBA_TLS_photometry(cPhotogrammetricProject * aPhProj,
                                     cMMVII_BundleAdj& aBA, eImatchCrit aMode, const std::string & aPatScan, double aSigma,
                                     const std::vector<std::string> & aInterp, double aScaleInit, double aScaleFinal, double aThreshold, int aNbPtsPerPatch) :
    cBA_TLS_base(aPhProj, aBA, aPatScan, aSigma, aInterp),
    mModeSim    (aMode),    // mode of matching
    mPertRad    (false),
    mNbPointByPatch (aNbPtsPerPatch),
    mVarScale(aScaleInit,aScaleFinal)
{
    // read images before 1st iteration // TODO: read only images that may correspond to scans?
    StdOut() << "Read images...\n";
    for (const auto aPtrCam : aBA.VSCPC())
    {
        // do not read other TLSs
        if (dynamic_cast<cTLS*>(aPtrCam))
            continue;
        auto & aImage = aPtrCam->LoadImage();
        if (mPertRad)
        {
            for (auto  aPix : aImage)
            {
                tREAL8 aMul =   (3+ sin(aPix.x()/70.0)) / 4.0;
                aImage.VI_SetV(aPix,aImage.VI_GetV(aPix)*aMul); // keep using ints?
            }
        }
    }

    InitEq(true);

    mThreshold = aThreshold;

    // Creation of the patches, choose a neigborhood around patch centers. TODO: adapt to images ground pixels size?
    if (mModeSim==eImatchCrit::eDifRad)
        mNbPointByPatch = 1;
    for (auto & aScanData: mVScans)
    {
        auto &aScan = aScanData.mLidarRaster;
        aScan->MakePatches(aScanData.mLPatches,aBA.VSCPC(),mNbPointByPatch,5,10);
        StdOut() << "Nb patches for " << aScan->NameImage() << ": " << aScanData.mLPatches.size() << "\n";
    }
}

void cBA_TLS_photometry::InitEq(bool aScanPoseUk)
{
    if (mModeSim==eImatchCrit::eDifRad)
        mEq = EqEqLidarImPonct (true,1,aScanPoseUk,true);
    else if (mModeSim==eImatchCrit::eCensus)
        mEq = EqEqLidarImCensus(true,1, aScanPoseUk,true);
    else if (mModeSim==eImatchCrit::eCorrel)
        mEq = EqEqLidarImCorrel(true,1, aScanPoseUk,true);
    else
    {
        MMVII_UnclassifiedUsEr("Bad enum for cBA_LidarPhotogra");
    }
}


cBA_TLS_photometry::~cBA_TLS_photometry()
{
}


//------------------------------------------------------

void cBA_TLS_photometry::UpdateInterpolatorScale(const cMMVII_BundleAdj& aBA)
{
    if (!mVarScale.HasChangedSincePreviousIter(mBA.Iter(), mBA.NbMaxIter()))
        return;

    double aScale = mVarScale.GetThreshold(mBA.Iter(), mBA.NbMaxIter());

    std::vector<std::string> aParamScaleInterpol = {"Scale", cStrIO<double>::ToStr(aScale), "1000"};
    aParamScaleInterpol.insert(aParamScaleInterpol.end(), mParamInterpol.begin(), mParamInterpol.end());
    delete mInterp;
    mInterp  = cDiffInterpolator1D::AllocFromNames(aParamScaleInterpol);
}


void cBA_TLS_photometry::UpdateWeightersMap()
{
    // no threshold variation for now
    for (auto & aScanDataA: mVScans)
    {
        auto &aScanA = aScanDataA.mLidarRaster;
        tREAL8 aSigma = 1.; // TODO use image res for W? aScanA->Sigma() converted with incidence?
        mDistWeightersMap[aScanA->NameImage()].reset(
            new cStdWeighterResidual(mSigmaFactor*aSigma, mThreshold / 2., mThreshold, 1));
    }
}


void cBA_TLS_photometry::AddObs()
{
    mMapNbUsedPatches.clear();

    if (mBA.Iter()==0)
    {
        CreateZbuffers(mPhProj, mBA, false, true);
    }

#ifdef SCANPHOTOSHOWPATCHES
    if (mBA.Iter()==mBA.NbMaxIter()-1)
    {
        for (const auto& aScanA : mVScans)
            for (size_t aKIm=0 ; aKIm<mBA.VSCPC().size() ; aKIm++)
            {
                cSensorCamPC * aCam = mBA.VSCPC()[aKIm]; // extract cam
                if (!dynamic_cast<cTLS*>(aCam))
                {
                    mMapPatchesRasters.try_emplace(aScanA.mLidarRaster->NameImage()+"_to_"+aCam->NameImage(),
                                                   aCam->InternalCalib()->SzPix());
                    auto & aPatchRaster = mMapPatchesRasters.at(aScanA.mLidarRaster->NameImage()+"_to_"+aCam->NameImage());
                    for (int y=0; y<aPatchRaster.ImR().DIm().SzY()-1;++y)
                        for (int x=0; x<aPatchRaster.ImR().DIm().SzX()-1;++x)
                            aPatchRaster.SetGrayPix({x,y}, aCam->GetGenImage()->GetVBL({x,y}));
                }
            }

        for (auto & aScan : mVScans)
        {
            for (size_t aKIm=0 ; aKIm<mBA.VSCPC().size() ; aKIm++)
            {
                cSensorCamPC * aCam = mBA.VSCPC()[aKIm]; // extract cam
                if (dynamic_cast<cTLS*>(aCam))
                    continue; // do not project to other TLS
                //int aNumPatch = -1;
                for (const auto& aPatch : aScan.mLPatches)
                {
                    //aNumPatch++;
                    int aNumPtPatch = -1;
                    //cPt3dr aCenterPtGround = aScan.mLidarRaster->Image2Ground(aPatch.mLPatchesP.front()); // debug
                    for (auto & aPtPatch: aPatch.mLPatchesP)
                    {
                        aNumPtPatch++;
                        cPt3dr aPtGround = aScan.mLidarRaster->Image2Ground(aPtPatch);
                        //cPt3dr aPtGround = aCenterPtGround + cPt3dr(0.01*aNumPtPatch,0,0);
                        if (!aCam->IsVisible(aPtGround))
                        {
                            if (aNumPtPatch==0)
                                break;
                            else
                                continue;
                        }
                        cPt2dr aPtImage = aCam->Ground2Image(aPtGround);

                        mMapPatchesRasters.at(aScan.mLidarRaster->NameImage()+"_to_"+aCam->NameImage())
                            .FillRectangle( (aNumPtPatch==0)?cPt3di(255,0,0):cPt3di(0,255,0),
                                           ToI(aPtImage)-cPt2di(SCANPHOTOSHOWPATCHES/2,SCANPHOTOSHOWPATCHES/2),
                                           ToI(aPtImage)+cPt2di(SCANPHOTOSHOWPATCHES/2,SCANPHOTOSHOWPATCHES/2),
                                           cPt3dr(0.,0.,0.));
                        //if (aNumPatch==8)
                        //    std::cout<<"Patch "<<aNumPatch<<" point "<<aNumPtPatch<<" scan "<<aPtPatch<<" gnd "<<aPtGround<<" im "<<aCam->NameImage()<<": "<<aPtImage<<"\n";
                    }
                }
            }
        }

        for (const auto& [aCpl, aIm] : mMapPatchesRasters)
        {
            std::string aPath = mPhProj->DirVisuAppli() + "PatchesTLS_it_" + ToStr(mBA.Iter()) + "_" + aCpl + ".tif";
            aIm.ToFile(aPath, {"COMPRESS=DEFLATE"});
        }
    }
#endif

    mLastResidual.Reset();
    mNbUsedPoints = 0;
    mNbUsedObs = 0;
    mNbUsableObs = 0;

    // update the interpolator and weighters map
    UpdateInterpolatorScale(mBA);
    UpdateWeightersMap();


    if (mModeSim==eImatchCrit::eDifRad)
    {
        for (auto & aScan : mVScans)
        {
            auto & aWeighter = mDistWeightersMap.at(aScan.mLidarRaster->NameImage());
            int aNbPatch = 0;
            for (const auto& aPatch : aScan.mLPatches)
            {
                Add1Patch(*aWeighter,
                          {aScan.mLidarRaster->Image2Ground(*aPatch.mLPatchesP.begin())},
                          aScan.mLidarRaster->NameImage(), aPatch.mHiddenOnImage, aNbPatch);
                aNbPatch++;
            }
        }
    }
    else
    {
        for (auto & aScan : mVScans)
        {
            auto & aWeighter = mDistWeightersMap.at(aScan.mLidarRaster->NameImage());
            int aNbPatch = 0;
            for (const auto& aPatch : aScan.mLPatches)
            {
            #ifdef NUMPATCHDEBUG
                if (aNbPatch <= NUMPATCHDEBUG)
                    std::cout<<aScan.mLidarRaster->NameImage()<<" patch "<<aNbPatch<<": "<<aPatch.mLPatchesP[0]<<"\n";
            #endif
                std::vector<cPt3dr> aVP;
                for (const auto aPt : aPatch.mLPatchesP)
                    aVP.push_back(aScan.mLidarRaster->Image2Ground(aPt));
                Add1Patch(*aWeighter,aVP,aScan.mLidarRaster->NameImage(), aPatch.mHiddenOnImage, aNbPatch);
                aNbPatch++;
            }
        }
    }

    if (mLastResidual.SW() != 0)
        StdOut() << Color::argument << " *[TLS-Photometry]: " << Color::end
                 <<" Residual Rad " << std::sqrt(mLastResidual.Average())
                 << " ("<<mVScans.size()<<" scans, "<<mNbUsedObs<<" obs, "<<mNbUsedPoints<<" points)\n";
    else
        StdOut() << Color::argument << " *[TLS-Photometry]: " << Color::end << "no obs\n";

    if ((mBA.Iter()==0)||(mBA.Iter()==mBA.NbMaxIter()-1))
        for (const auto& [aCpl, aNb] : mMapNbUsedPatches)
            StdOut() <<  aCpl << ": " << aNb << " patches\n";
}


// ---------------------------------------------------------------------------


void cBA_TLS_photometry::SetVUkVObs
    (
        const cPt3dr&           aPGround,
        std::vector<int> *      aVIndUk,
        std::vector<tREAL8> &   aVObs,
        const cData1ImTLSPhgr & aData,
        int                     aKPt
        )
{
    cTLS * aScan = mBA.MapTLS().at(aData.mScanAName);
    cPt3dr aPScan = aScan->Pt_W2L(aPGround);  // coordinate of point in ground system
    cSensorCamPC * aCam = mBA.VSCPC().at(aData.mKIm);  // extract the camera
    cPt3dr aPCam = aCam->Pt_W2L(aPGround);  // coordinate of point in image system
    tProjImAndGrad aPImGr = aCam->InternalCalib()->DiffGround2Im(aPCam); // compute proj & gradient

    // Vector of indexes of unknwons
    if (aVIndUk)
    {
        aScan->PushIndexes(*aVIndUk);      // add the unknowns [C,R] of the scan
        aCam->PushIndexes(*aVIndUk);       // add the unknowns [C,R] of the camera
    }

    // vector that will contain values of observation at this step
    aScan->Pose_WU().PushObs(aVObs,false); // no transpose for scan
    aCam->Pose_WU().PushObs(aVObs,true);  // true because we transpose: we use W->C, which is the transposition of IJK : C->W

    aPScan.PushInStdVector(aVObs);   //
    aPCam.PushInStdVector(aVObs);

    aPImGr.mGradI.PushInStdVector(aVObs);  // Grad Proj/PCam
    aPImGr.mGradJ.PushInStdVector(aVObs);

    auto [aRad0,aGradIm] = aData.mVGr.at(aKPt);  // Radiom & grad
    aVObs.push_back(aRad0);
    aGradIm.PushInStdVector(aVObs);
}


std::pair<int,tREAL8> cBA_TLS_photometry::AddPatchDifRad(const cBasicWeighter<tREAL8> &aWeighter,
     const std::vector<cPt3dr> & aVPatchPtGnd,
     const std::vector<cData1ImTLSPhgr> &aVData,
     int aPatchNum)
{
     // read the solver now, because was not initialized at creation
     cResolSysNonLinear<tREAL8> *  aSys = mBA.Sys();

     cComputeStdDev<tREAL8>   aStdDev;    // compute the standard deviation of projected radiometry (indicator)

     cWeightAv<tREAL8,tREAL8> aWAv;       // compute average of image for radiom unknown
     for (const auto & aData : aVData)
     {
         tREAL8 aValIm = aData.mVGr.at(0).first;   // value of first/central pixel in this image
         aWAv.Add(1.0,aValIm);
         aStdDev.Add(1.0,aValIm);  // compute std deviation
     }


     cPt3dr    aPGround = aVPatchPtGnd.at(0);
     std::vector<tREAL8> aVTmpAvg{aWAv.Average()};  // vector for initializingz the temporay (here 1 = average)
     cSetIORSNL_SameTmp<tREAL8>  aStrSubst(aVTmpAvg); // structure for handling schurr eliminatio,
     // parse the data of the patch
     for (const auto & aData : aVData)
     {
         std::vector<int>       aVIndUk{-1}; // first one is a temporary (convention < 0)
         std::vector<tREAL8>    aVObs;
         SetVUkVObs (aPGround,&aVIndUk,aVObs,aData,0);
            
         // accumulate the equation involving the radiom
         aSys->R_AddEq2Subst(aStrSubst,mEq,aVIndUk,aVObs,aWeighter);
     }
     // do the substitution & add the equation reduced (Schurr complement)
     aSys->R_AddObsWithTmpUK(aStrSubst,mBA.CurLVMParam());
     return {aVData.size(), Square(aStdDev.StdDev(1e-5))};
}

std::pair<int, tREAL8> cBA_TLS_photometry::AddPatchCensus(const cBasicWeighter<tREAL8> & aWeighter,
     const std::vector<cPt3dr> & aVPatchPtGnd,
     const std::vector<cData1ImTLSPhgr> &aVData,
     int aPatchNum)
{
     // read the solver now, because was not initialized at creation
     cResolSysNonLinear<tREAL8> *  aSys = mBA.Sys();
     for (size_t aKPt=1; aKPt<aVPatchPtGnd.size() ; aKPt++)
     {
         // -------------- [1] Calculate the average ratio on all images --------------------
         cWeightAv<tREAL8,tREAL8> aAvRatio;  // stuct for averaging ratio
         for (const auto & aData : aVData)
         {
             tREAL8 aV0 = aData.mVGr.at(0).first;            // radiom of central pixel
             tREAL8 aVK = aData.mVGr.at(aKPt).first;         // radiom of neighbour
             aAvRatio.Add(1.0,NormalisedRatioPos(aV0,aVK)) ; // acumulate the ratio
         }
         std::vector<tREAL8> aVTmpAvg({aAvRatio.Average()});  // vector of value of temporary unknowns

         // -------------- [2] Add the observation --------------------
         cSetIORSNL_SameTmp<tREAL8>  aStrSubst(aVTmpAvg);  // structure for schur complement
         for (const auto & aData : aVData) // parse all the images
         {
             std::vector<int>  aVIndUk{-1} ;  // indexe of unknown
             std::vector<tREAL8>  aVObs;      // observation/context

             SetVUkVObs(aVPatchPtGnd.at(0)  ,&aVIndUk,aVObs,aData,0);            // add unkown AND observations
             SetVUkVObs(aVPatchPtGnd.at(aKPt),nullptr ,aVObs,aData,aKPt);        // add ONLY observations
             aSys->R_AddEq2Subst(aStrSubst,mEq,aVIndUk,aVObs,aWeighter); // add the equation in Schurr structure
         }
         // add all the equation to the system with Schurr's elimination
         aSys->R_AddObsWithTmpUK(aStrSubst,mBA.CurLVMParam());
     }
     return {aVData.size(), NAN};
}



void  cBA_TLS_photometry::Add1Patch(const cBasicWeighter<tREAL8> &aWeighter,
                                  const std::vector<cPt3dr> & aVPatchPtGnd,
                                  const std::string & aScanName,
                                  const std::unordered_set<std::string> &aHiddenOnImage, int aPatchNum)
{
     std::vector<cData1ImTLSPhgr> aVData; // for each image where patch is visible will store the data

     //  Parse all the image, we will select the images where all point of a patch are visible
     //std::cout<<"New patch\n";
     for (size_t aKIm=0 ; aKIm<mBA.VSCPC().size() ; aKIm++)
     {
#ifdef NUMPATCHDEBUG
         if ((aPatchNum<=NUMPATCHDEBUG))
             std::cout<<"Try Patch "<<aPatchNum<<" on im "<<aKIm<<"\n";
#endif
          cSensorCamPC * aCam = mBA.VSCPC()[aKIm]; // extract cam
          if (dynamic_cast<cTLS*>(aCam))
             continue; // do not project to other TLS
          // 1st test: zbuffer visibility
          //std::cout<<"Im "<<aScanBData.mScanName<<" patch "<<aPatch.mId<<" vis "<<aPatch.mImVisible.at(aScanBData.mScanName)<<"\n";
          if (aHiddenOnImage.count(aCam->NameImage())>0)
          {
#ifdef NUMPATCHDEBUG
              if ((aPatchNum<=NUMPATCHDEBUG))
                  std::cout<<"Hidden\n";
#endif
              continue;
          }
          auto & aGenDIm = aCam->LoadImage();
          if (aCam->IsVisible(aVPatchPtGnd.at(0))) // first test : is central point visible
          {
              cData1ImTLSPhgr  aData; // data that will be filled
              aData.mScanAName = aScanName;
              aData.mKIm = aKIm;
              for (size_t aKPt=0 ; aKPt<aVPatchPtGnd.size() ; aKPt++) // parse the points of the patch
              {
                   cPt3dr aPGround = aVPatchPtGnd.at(aKPt);
                   if (aCam->IsVisible(aPGround))  // is the point visible in the camera
                   {
                        cPt2dr aPIm = mBA.VSCPC()[aKIm]->Ground2Image(aPGround); // extract the image  projection
#ifdef NUMPATCHDEBUG
                        if ((aPatchNum<=NUMPATCHDEBUG)&&(aKPt==0)) // show central point info
                           std::cout<<"Patch "<<aPatchNum<<" Gnd: "<<aPGround<< " on "<< mBA.VSCPC()[aKIm]->NameImage()<<": "<<aPIm<<"\n";
#endif
                        if (!aPIm.IsValid())
                        {
#ifdef NUMPATCHDEBUG
                            if ((aPatchNum<=NUMPATCHDEBUG)&&(aKPt==0)) // show central point info
                                std::cout<<"Invalid\n";
#endif
                           continue;
                        }
                        if (aGenDIm.InsideInterpolator(*mInterp,aPIm,1.0))  // is it sufficiently inside
                        {
                            auto aVGr = aGenDIm.GetValueAndGradInterpol(*mInterp,aPIm); // extract pair Value/Grad of image
                            if ((aVGr.first==0)||(aVGr.first==255)) // refuse saturated pixels TODO improve criteria!
                                continue;
                            aData.mVGr.push_back(aVGr); // push it at end of stack
                        #ifdef NUMPATCHDEBUG
                            if ((aPatchNum<=NUMPATCHDEBUG)&&(aKPt==0)) // show central point info
                                std::cout<<"Used\n";
                        #endif
                        } else {
#ifdef NUMPATCHDEBUG
                            if ((aPatchNum<=NUMPATCHDEBUG)&&(aKPt==0)) // show central point info
                                std::cout<<"Outside interpol\n";
#endif
                        }
                   } else {
#ifdef NUMPATCHDEBUG
                       if ((aPatchNum<=NUMPATCHDEBUG)&&(aKPt==0)) // show central point info
                           std::cout<<"Not visible\n";
#endif
                   }
              }
              //  Does all the point of the patch were inside the image ?
              if (aData.mVGr.size() == aVPatchPtGnd.size())
              {
                  aVData.push_back(aData); // memorize the data for this image
              }
          }
     }
     //std::cout<<"\n";

     // if less than 2 images : nothing valuable to do
     if (aVData.size()<2) return;

#ifdef NUMPATCHDEBUG
     // debug patch
     int aPixSz = 15;
     int aSpaceSz = 1;
     if (aPatchNum<=NUMPATCHDEBUG)
     {
         std::cout<<"Try to draw patch "<<aPatchNum<<"\n";
         for (const auto & aData : aVData)
         {
            if (aData.mVGr.size() != mNbPointByPatch)
            {
                 std::cout<<"Not all points visible ("<<aData.mVGr.size()<<"/"<<mNbPointByPatch<<")\n";
                 continue; // not enougth data to export correctly
            }
            int aW = sqrt(aData.mVGr.size());
            cRGBImage  aImDist8b(cPt2di(aW, aW)*(aPixSz+aSpaceSz)+cPt2di(aSpaceSz,aSpaceSz), cRGBImage::Gray128);
            int aI = 0;
            int aJ = 0;
            // make a vect of gray in correct order
            cDenseVect<tREAL8> aVGrOrdered(aData.mVGr.size());
            for (size_t i=0; i<aData.mVGr.size() ; ++i)
            {
                if (i==0)
                    aVGrOrdered(aData.mVGr.size()/2) = aData.mVGr[0].first; //center
                else if (i<=aData.mVGr.size()/2)
                    aVGrOrdered(i-1) = aData.mVGr[i].first;
                else
                    aVGrOrdered(i) = aData.mVGr[i].first;
            }

            cDenseVect<tREAL8> aVGrOrderedNormed = NormalizeMoyVar(aVGrOrdered);  // noramlize value
            auto aMin = aVGrOrderedNormed.Min();
            auto aMax = aVGrOrderedNormed.Max();

            for (size_t i=0; i<aData.mVGr.size(); ++i)
            {
                auto aV = (aVGrOrderedNormed(i)-aMin)/(aMax-aMin)*255;
                aImDist8b.FillRectangle(cPt3di(aV,aV,aV),
                                        cPt2di(aI, aJ)*(aPixSz+aSpaceSz)+cPt2di(aSpaceSz,aSpaceSz),
                                        cPt2di(aI+1, aJ+1)*(aPixSz+aSpaceSz),
                                        cPt3dr(0.,0.,0.));
                //aImDist8b.RawSetPoint(cPt2di(aI, aJ)*(aPixSz+aSpaceSz), aV, aV, aV);
                aI++;
                if (aI==aW)
                {
                    aJ++;
                    aI = 0;
                }
            }
            std::string aPath = mPhProj->DirVisuAppli() + "patch_" + ToStr(aPatchNum,3) + "_iter" + ToStr(mBA.Iter(),1)
                                + "_" + mBA.VSCPC()[aData.mKIm]->NameImage() + ".png";
            aImDist8b.ToFile(aPath);
            std::cout<<"Patch "<<aPatchNum<<" debug: "<<aPath<<"\n";
         }
     }
#endif

     mNbUsedPoints++;

     // accumlulate for computing average of deviation
     // mLastResidual.Add(1.0,  (aStdDev.StdDev(1e-5) *aVData.size()) / (aVData.size()-1.0));
     // mLastResidual.Add(1.0,  (aStdDev.StdDev(1e-5) ) );
     //mLastResidual.Add(aVData.size(),  Square(aStdDev.StdDev(1e-5) ) );

     int aNb = 0;
     tREAL8 aRes2 = 0.;
     if (mModeSim==eImatchCrit::eDifRad)
     {
         std::tie(aNb, aRes2) = AddPatchDifRad(aWeighter,aVPatchPtGnd,aVData, aPatchNum);
     }
     else if (mModeSim==eImatchCrit::eCensus)
     {
         std::tie(aNb, aRes2) = AddPatchCensus(aWeighter,aVPatchPtGnd,aVData, aPatchNum);
     }
     else if (mModeSim==eImatchCrit::eCorrel)
     {
         std::tie(aNb, aRes2) = AddPatchCorrel(aWeighter,aVPatchPtGnd,aVData, aPatchNum);
     }
     mNbUsedObs+=aNb;
     mLastResidual.Add(aNb,  aRes2 );
}

//-------------------------------------------------------------


std::pair<int, tREAL8> cBA_TLS_photometry::AddPatchCorrel(const cBasicWeighter<tREAL8> &aWeighter,
     const std::vector<cPt3dr> & aVPatchPtGnd,
     const std::vector<cData1ImTLSPhgr> &aVData,
     int aPatchNum)
{
    // read the solver now, because was not initialized at creation
    cResolSysNonLinear<tREAL8> *  aSys = mBA.Sys();
    // -------------- [1] Compute the normalized values --------------------
    size_t aNbPt = aVPatchPtGnd.size();
    //  vector that will store the normalized value (Avg=0, Sigma=1)
    cDenseVect<tREAL8>  aVMedian(aNbPt,eModeInitImage::eMIA_Null);

    //  memorize the radiometries of images as vector
    std::vector<cDenseVect<tREAL8>>  aListVRad;
    // memorize normalized radiometries for median
    std::vector<cDenseVect<tREAL8>>  aListVRadNorm;
    for (const auto & aData : aVData)
    {
        // change to vecor format
        cDenseVect<tREAL8> aV(aNbPt);
        for (size_t aK=0 ; aK< aNbPt ; aK++)
        {
            aV(aK)  = aData.mVGr.at(aK).first;
        }
        aListVRad.push_back(aV);
        aListVRadNorm.push_back(NormalizeMoyNorm2(aV));  // normalize value

    }
    for (size_t aK=0 ; aK< aNbPt ; aK++)
    {
        std::vector<tREAL8> aVV(aVData.size());
        for (size_t aJ=0 ; aJ< aVData.size() ; aJ++)
        {
            aVV[aJ] = aListVRadNorm[aJ](aK);
        }
        aVMedian(aK) = NonConstMediane(aVV);
    }
    aVMedian =  NormalizeMoyNorm2(aVMedian);  // re normalized

    // -------------- [2] Intialize the temporary  --------------------

    /*  Say we have N points, M images,  tempory values will be stored "a la queue leu-leu" as :
               R1 .. RN  A0  B0 A1 B1 ... AM BM
             * where Ri are the unknown radiometry of the normalize patch
             * where Aj are the unkonw for tranfering radiom of image j to normalize patch such that

                 Ri =  Aj Imj(pij) + Bj

             Noting pij the projection of Pi in Imj
     */

    std::vector<tREAL8> aVTmp = aVMedian.ToStdVect(); // push first values of normalized patch
    int aK0Im = aVTmp.size();

    // push the initial values of Aj Bj
    std::vector<int> aVIndexUsedImages;
    int aNumIm = -1;
    tREAL8 aMeanRes2 = 0.;
    for (const auto &  aVRad : aListVRad)
    {
        aNumIm++;
        auto [A,B] =  LstSq_Fit_AxPBEqY(aVRad,aVMedian);  // solve  Ri = Aj Imj + Bj
        // get residuals
        cDenseVect<tREAL8> aVect1(aNbPt,eModeInitImage::eMIA_V1);
        auto aRes = sqrt((A * aVRad + aVect1*B - aVMedian).SqL2Norm(false)); //quadratic mean residual for stddev=1 images
        // zncc = 1-aRes/2 ?
        auto aW = aWeighter.WeightOfResidual({aRes})[0];
#ifdef NUMPATCHDEBUG
        if (aPatchNum<=NUMPATCHDEBUG)
            StdOut() << "patch " << aPatchNum << " im " << aNumIm << " A=" << A << " B=" << B << " res=" << aRes << " W=" << aW << "\n";
#endif
        if (aW==0)
        {
#ifdef NUMPATCHDEBUG
            if (aPatchNum<=NUMPATCHDEBUG)
                StdOut() << "patch image rejected\n";
#endif
            continue; // patch too far
        }
        if (fabs(A)<1e-10)
            return {0,0.}; // patch in a saturated area
        aVTmp.push_back(A); // add tmp unknown for Aj
        aVTmp.push_back(B); // add tmp unknown for Bj
        aVIndexUsedImages.push_back(aNumIm);
        aMeanRes2 += aRes*aRes;
    }
    if (aVIndexUsedImages.size()<2)
        return {0,0.}; // this patch does not have enought suitable images

    for (auto & aData: aVData)
    {
        auto aCplId = std::pair(aData.mScanAName, mBA.VSCPC().at(aData.mKIm)->NameImage());
        if (mMapNbUsedPatches.count(aCplId)==0)
            mMapNbUsedPatches[aCplId] = 1;
        else
            mMapNbUsedPatches[aCplId]++;
    }

    // use the same weight for each point eq
    auto aRes = sqrt(aMeanRes2/aVIndexUsedImages.size());
    auto aW = aWeighter.WeightOfResidual({aRes})[0];
#ifdef NUMPATCHDEBUG
    if (aPatchNum<=NUMPATCHDEBUG)
        StdOut() << "patch " << aPatchNum << " res=" << aRes << " W=" << aW << "\n";
#endif
    cSetIORSNL_SameTmp<tREAL8>  aStrSubst(aVTmp); // structure for handling schurr eliminatio,

        // three structure for forcing conservation of normalizattion (Avg,Sigma) for VMoy
        std::vector<int> aVIndPt;       // indexe of unkown of norm radiom
    std::vector<tREAL8> aVFixAvg;   // vector for forcing average
    std::vector<tREAL8> aVFixVar;   // vector for forcing std dev

    // -------------- [3] Add the equation  --------------------


    for (int aKPt=0 ; aKPt <  (int) aNbPt ; aKPt++)  // parse all points
    {
        int aIndPt = -(1+aKPt);     // indexe of point are {-1,-2,....}
        aVIndPt.push_back(aIndPt);  // accumulat set of global indexe of unknown patch
        aVFixAvg.push_back(1.0);     //  Sum Rk = 0 => all weight = 1
        //  S(R+dR) ^ 2 = 1  ;  S (2 R dR ) = 1 - S(R^2)  ; but S(R^2)=1 by construction ...
        aVFixVar.push_back(2*aVMedian(aKPt));

        int aNumUsedIm = 0; // for uk index
        for (auto aKIm: aVIndexUsedImages)
        {
            int aIndIm = -(1+aK0Im+2*aNumUsedIm);  // compute indexe assumming "a la queue leu-leu"
            std::vector<int>       aVIndUk{aIndPt,aIndIm,aIndIm-1} ;  // indexes of 3 unknown
            std::vector<tREAL8>    aVObs;  // vector of observations
            SetVUkVObs (aVPatchPtGnd.at(aKPt),&aVIndUk,aVObs,aVData.at(aKIm),aKPt);  // read obs & global Uk
            //std::cout<<"ind: ";
            //for (auto &v: aVIndUk)
            //    std::cout<<v<<" ";
            //std::cout<<"\n";
            aSys->R_AddEq2Subst(aStrSubst,mEq,aVIndUk,aVObs,aW);  // add equation in tmp struct
            aNumUsedIm++;
        }
    }

    // TODO: check weights with patch size
    auto aW0 = aWeighter.WeightOfResidual({0.})[0];

    aStrSubst.AddOneLinearObs(aW0*aNbPt,aVIndPt,aVFixAvg,0.0);  // force average
    aStrSubst.AddOneLinearObs(aW0*aNbPt,aVIndPt,aVFixVar,0.0);  // force standard dev

    aMeanRes2 = aMeanRes2/(aVIndexUsedImages.size()*aVIndexUsedImages.size());
    aSys->R_AddObsWithTmpUK(aStrSubst,mBA.CurLVMParam());
    return {aVIndexUsedImages.size(),aMeanRes2};
}


//-------------------------------------------------------------


cBasicWeighter<tREAL8> * cWeighterParam::MakeWeighter(double aCurrThreshold, double aSigma) const
{
    switch (Mode) {
    case eModeWeighter::eStd:
        MMVII_INTERNAL_ASSERT_User(VParams.size()==2,eTyUEr::eBadEnum,"Weighter mode "+MMVII::ToStr(Mode)+" must have 2 params");
        return new cStdWeighterResidual(aSigma, aCurrThreshold*2, aCurrThreshold*VParams.at(0), VParams.at(1));
        break;
    case eModeWeighter::eLin:
        MMVII_INTERNAL_ASSERT_User(VParams.size()==1,eTyUEr::eBadEnum,"Weighter mode "+MMVII::ToStr(Mode)+" must have 1 param");
        return new cLinearWeighterResidual(aSigma, aCurrThreshold, aCurrThreshold*VParams.at(0));
        break;
    case eModeWeighter::eNbVals:
        MMVII_INTERNAL_ASSERT_User(false,eTyUEr::eBadEnum,"Weighter mode "+MMVII::ToStr(Mode)+" not allowed!");
        return nullptr;
    }
    return nullptr;
}



cBA_TLS_TLS::cBA_TLS_TLS(cPhotogrammetricProject * aPhProj,
                         cMMVII_BundleAdj& aBA, const std::string & aPatScan, double aSigma,
                         const cPt2dr &ThresholdDistInitFinal, const cPt2dr &ThresholdAngInitFinal, const std::vector<std::string> & aInterpD,
                         const cWeighterParam & aWParamD, const cWeighterParam &aWParamA) :
    cBA_TLS_base(aPhProj, aBA, aPatScan, aSigma, aInterpD), mWParamDist(aWParamD), mWParamAng(aWParamA),
    mDistThreshold(ThresholdDistInitFinal.x(),ThresholdDistInitFinal.y()),
    mAngThreshold(ThresholdAngInitFinal.x(),ThresholdAngInitFinal.y())
{
    mEq = EqEqLidarLidar (true,1,true);

    MMVII_INTERNAL_ASSERT_User((ThresholdAngInitFinal.x()>=0) && (ThresholdAngInitFinal.x()<=180)
                               && (ThresholdAngInitFinal.y()>=0) && (ThresholdAngInitFinal.y()<=180),
                               eTyUEr::eBadOptParam,"Normal angle tolerance must be inside [0,180], got "+ToStr(ThresholdAngInitFinal));

    // Creation of the patches, here just center point
    for (auto & aScanData: mVScans)
    {
        auto & aScan = aScanData.mLidarRaster;
        aScan->MakePatches(aScanData.mLPatches,{},1,5,1.);
        StdOut() << "Nb patches for " << aScan->NameImage()<< ": " << aScanData.mLPatches.size() << "\n";

        //for (auto &aTestRasterPoint: {cPt2di(10672,2238), cPt2di(2552,2121) })
        //    StdOut() << "Test " << aScanData.mScanName << " " << aTestRasterPoint << ": "
        //             << aScanData.mLidarRaster->Image2Ground(aTestRasterPoint) <<"\n";
    }

}

cBA_TLS_TLS::~cBA_TLS_TLS()
{
}


void cBA_TLS_TLS::UpdateWeightersMap()
{
    mCurrDistThreshold = mDistThreshold.GetThreshold(mBA.Iter(), mBA.NbMaxIter());

    for (auto & aScanDataA: mVScans)
    {
        auto &aScanA = aScanDataA.mLidarRaster;
        for (auto & aScanDataB: mVScans)
        {
            auto &aScanB = aScanDataB.mLidarRaster;
            tREAL8 aSigmaAB = sqrt(aScanA->Sigma()*aScanA->Sigma()
                                   +aScanB->Sigma()*aScanB->Sigma());
            //mWeightersMap[aScanA->NameImage()+"-"+aScanB->NameImage()].reset(
                //= cStdWeighterResidual(sqrt(aWFactor)*aSigmaAB, aTh / 30., aTh, 1); // simulate least L1 with 1/31 of weight before exclusion
                //= cStdWeighterResidual(sqrt(aWFactor)*aSigmaAB, aTh / 9., aTh, 1); // simulate least L1 with 1/10 of weight before exclusion
                //new cStdWeighterResidual(sqrt(aWFactor)*aSigmaAB, -1, aTh, 1) // least squares better for final convergence since exclusion methods are efficient
                //new cLinearWeighterResidual(sqrt(aWFactor)*aSigmaAB, aTh, aTh*10)
                //);

            mDistWeightersMap[aScanA->NameImage()+"-"+aScanB->NameImage()].reset(
                mWParamDist.MakeWeighter(mCurrDistThreshold, mSigmaFactor*aSigmaAB)
            );
        }
    }

    mCurrAngThreshold = mAngThreshold.GetThreshold(mBA.Iter(), mBA.NbMaxIter());
    mWeighterAngle.reset(
        mWParamAng.MakeWeighter(mCurrAngThreshold, 1.)
    );
}


void cBA_TLS_TLS::AddObs()
{
    mMapNbUsedPatches.clear();

    if (mBA.Iter()>=0)
    {
        //CreateZbuffers(mPhProj, mBA, true, true); // useless for lidarlidar
    }

#ifdef SCANSCANSHOWPATCHES
    if (mBA.Iter()==mBA.NbMaxIter()-1)
    {
        for (const auto& aScanA : mVScans)
            for (const auto& aScanB : mVScans)
                if (aScanA.mLidarRaster!=aScanB.mLidarRaster)
                {
                    mMapPatchesRasters.try_emplace(aScanA.mLidarRaster->NameImage()+"_to_"+aScanB.mLidarRaster->NameImage(),
                                                   aScanA.mLidarRaster->InternalCalib()->SzPix()/SCANSCANSHOWPATCHES + cPt2di(1,1),
                                                   nullptr,eModeInitImage::eMIA_Null);
                    auto & aPatchRaster = mMapPatchesRasters.at(aScanA.mLidarRaster->NameImage()+"_to_"+aScanB.mLidarRaster->NameImage()).DIm();
                    for (int y=0; y<aPatchRaster.SzY();++y)
                        for (int x=0; x<aPatchRaster.SzX();++x)
                            aPatchRaster.SetV({x,y}, 999);
                }
    }
#endif

    mLastResidual.Reset();
    mNbUsedPoints = 0;
    mNbUsedObs = 0;
    mNbUsableObs = 0;

    // update the weighters map
    UpdateWeightersMap();

    for (auto & aScan : mVScans)
    {
#ifdef TLSTLSEBUG
        cIm2D<tREAL4> aResImage(aScan.mLidarRaster->InternalCalib()->SzPix(),0,eModeInitImage::eMIA_Null);
        auto & aResImageData = aResImage.DIm();
        int aPtSize = 1 + aScan.mLidarRaster->PixelDomain().Sz().x()/1000;
        if (mBA.Iter()%TLSTLSEBUG==0)
        {
            for (int y=0; y<aScan.mLidarRaster->InternalCalib()->SzPix().y();++y)
                for (int x=0; x<aScan.mLidarRaster->InternalCalib()->SzPix().x();++x)
                    aResImageData.SetV({x,y}, 999);
        }
#endif

        for (const auto& aPatch : aScan.mLPatches)
        {
            //if (*aPatch.begin()==cPt2di(4278, 2245)) //10677, 2481
            //    std::cout<<"!\n";
            [[maybe_unused]] auto aMinRes = Add1Patch(aPatch, aScan);
#ifdef TLSTLSEBUG
            if (mBA.Iter()%TLSTLSEBUG==0)
            {
                auto aC = *aPatch.mLPatchesP.begin();
                for (int y=aC.y()-aPtSize+1; y<aC.y()+aPtSize;++y)
                    for (int x=aC.x()-aPtSize+1; x<aC.x()+aPtSize;++x)
                        aResImageData.SetVTruncIfInside({x,y}, std::isnan(aMinRes)?999:aMinRes);
            }
#endif
        }

#ifdef TLSTLSEBUG
        if (mBA.Iter()%TLSTLSEBUG==0)
        {
            std::string aPath = mPhProj->DirVisuAppli() + aScan.mLidarRaster->NameImage() + "_iter_" + ToStr(mBA.Iter())+ ".tif";
            aResImageData.ToFile(aPath, {"COMPRESS=DEFLATE"});
        }
#endif

    }
    if (mLastResidual.SW() != 0)
    {
        StdOut() << Color::argument << " *[TLS-TLS]: " << Color::end
                 << " Residual dist " << std::sqrt(mLastResidual.Average())
                 << "m ("<<mVScans.size()<<" scans, "<<mNbUsedObs<<" obs="<< 100.*mNbUsedObs/mNbUsableObs
                 <<"%, "<<mNbUsedPoints<<" points)\n";
        //for (auto & aScan:mVScans)
        //    StdOut() << aScan.mLidarRaster->NameImage()<< " " << aScan.mLidarRaster->Center().x() <<
        //         std::setprecision(10) << " " << aScan.mLidarRaster->Center().y()<< " " << aScan.mLidarRaster->Center().z() << "\n";
        //std::cout<<"res "<<mVScans.back().mLidarRaster->NameImage()<<" "<<
        //    Norm2(mVScans.back().mLidarRaster->Pose().Tr()-cPt3dr(33.297130088694878,-87.36423921377633, 111.161358924214895))<<"\n";
    }
    else
        StdOut() << "  * Lid/Lid: no obs\n";

    if ((mBA.Iter()==0)||(mBA.Iter()==mBA.NbMaxIter()-1))
    {
        //for (const auto& [aCpl, aNb] : mMapNbUsedPatches)
        //    StdOut() <<  aCpl << ": " << aNb << " patches\n";

        tDMatR aNbPatchesMat(mVScans.size(),mVScans.size(),eModeInitImage::eMIA_Null);
        for (const auto& [aCpl, aNb] : mMapNbUsedPatches)
            aNbPatchesMat.SetElem(mIndexesScans.at(aCpl.first),mIndexesScans.at(aCpl.second),aNb);
        //StdOut() << aNbPatchesMat <<"\n";

        std::vector<std::string> aVNames;
        for (const auto& aScan : mVScans)
            aVNames.push_back(SplitString(aScan.mLidarRaster->NameImage(),".").at(0));
        StdOut() << "Patches visibility (col to row):\n";

        ShowMatrixWithNames(aNbPatchesMat, aVNames, aVNames);
    }

#ifdef SCANSCANSHOWPATCHES
    if (mBA.Iter()==mBA.NbMaxIter()-1)
    {
        for (const auto& [aCpl, aIm] : mMapPatchesRasters)
        {
            std::string aPath = mPhProj->DirVisuAppli() + "Patches_iter_" + ToStr(mBA.Iter()) + "_" + aCpl + ".tif";
            cIm2D<tREAL4> aZoomed = aIm.EnlargeInt(SCANSCANSHOWPATCHES);
            aZoomed.DIm().ToFile(aPath, {"COMPRESS=DEFLATE"});
        }
    }
#endif

#ifdef EXPORTREPROJTLS
    if (mBA.Iter()==mBA.NbMaxIter()-1)
    {
        // reproject intensity for scans with common patches
        for (const auto& [aCpl, aNb] : mMapNbUsedPatches)
        {
            std::string aPath = mPhProj->DirVisuAppli() + "Reproj_on_" + aCpl.first + "_intensity_from_" + aCpl.second + ".tif";
            cTLS* aScanA =  mBA.MapTLS().at(aCpl.first);
            cTLS* aScanB =  mBA.MapTLS().at(aCpl.second);
            auto aProjection = aScanA->projectIntensityFrom(*aScanB);
            aProjection.DIm().ToFile(aPath, {"COMPRESS=DEFLATE"});
        }
    }
#endif
}


void cBA_TLS_TLS::SetVUkVObs
    (const cPt3dr&           aPGround,
     std::vector<int> *      aVIndUk,
     std::vector<tREAL8> &   aVObs,
     const cData1ImTLSPhgr & aData,
     int                     aKPt
     )
{
    cTLS * aScanA = mBA.MapTLS().at(aData.mScanAName);
    cPt3dr aPScanA = aScanA->Pt_W2L(aPGround);  // coordinate of point in ground system
    cTLS * aScanB = mBA.MapTLS().at(aData.mScanBName);
    cPt3dr aPScanB0 = aScanB->Pt_W2L(aPGround);  // coordinate of point in image system
    tProjImAndGrad aPImGr = aScanB->InternalCalib()->DiffGround2Im(aPScanB0); // compute proj & gradient

    // Vector of indexes of unknwons
    if (aVIndUk)
    {
        aScanA->PushIndexes(*aVIndUk);      // add the unknowns [C,R] of the scan
        aScanB->PushIndexes(*aVIndUk);       // add the unknowns [C,R] of the camera
    }

    // vector that will contain values of observation at this step
    aScanA->Pose_WU().PushObs(aVObs,false); // no transpose for scan
    aScanB->Pose_WU().PushObs(aVObs,true);  // true because we transpose: we use W->C, which is the transposition of IJK : C->W

    aPScanA.PushInStdVector(aVObs);   //
    aPScanB0.PushInStdVector(aVObs);

    aPImGr.mGradI.PushInStdVector(aVObs);  // Grad Proj/PCam
    aPImGr.mGradJ.PushInStdVector(aVObs);

    auto [aRad0,aGradIm] = aData.mVGr.at(aKPt);  // Radiom & grad
    aVObs.push_back(aRad0);
    aGradIm.PushInStdVector(aVObs);

    /*for (auto &aV:aVObs)
    {
        if ((!std::isfinite(aV))||std::isnan(aV))
        {
            MMVII_INTERNAL_ASSERT_tiny(false,"not normal");
        }
    }*/
}

tREAL8 cBA_TLS_TLS::Add1Patch(const cTLSPatch &aPatch, const cTLSBAData & aScanAData)
{
    //tREAL8 aStatstNormalDiffMinCos = cos(60*M_PI/180);
    tREAL8 aStatsMaxDist = 0.2;

    auto & aScanA = aScanAData.mLidarRaster;
    cPt2dr aPatchCenterA = ToR(*aPatch.mLPatchesP.begin());
    // TODO: use mInterpolD or normal (adaptative) interpol??
    //auto aInterpolA = aScanA->getNormalInterpolator(aPatchCenterA);
    cPt3dr aPGround = aScanA->Image2Ground(aPatchCenterA); // TODO why Image2Ground works better than Image2Ground_Interpol??
    std::vector<cData1ImTLSPhgr> aVData; // for each image where patch is visible will store the data
    cWeightAv<tREAL8>   aAvgRes;    // compute average residual
    tREAL8 aMinResidual = INFINITY;
    cPt3dr aNormalGndA = aScanA->Pose().Rot().Value(aPatch.mNormalInstr);

    #ifdef TLSTLSEBUG
    std::cout<<"ScanA: "<<aScanA->NameImage()<<" Patch "<<aPatch.mId<<": "<<aPatchCenterA<<" -> Gnd: "<<aPGround<<"\n";
    #endif
    //  Parse all the scans B, we will select the ones where the patch is visible
    for (auto & aScanBData: mVScans)
    {
        auto & aScanB = aScanBData.mLidarRaster;
        auto & aWeighter = mDistWeightersMap.at(aScanA->NameImage()+"-"+aScanB->NameImage());
        if (aScanB->NameImage()==aScanA->NameImage())
            continue; // no obs on the same scan

        // 1st test: zbuffer visibility
        #ifdef TLSTLSEBUG
        std::cout<<"On scan B "<<aScanB->NameImage()<<": ";
        #endif
        if (aPatch.mHiddenOnImage.count(aScanB->NameImage())>0)
        {
            #ifdef TLSTLSEBUG
            std::cout<<" hidden\n";
            #endif

            #ifdef SCANSCANSHOWPATCHES
            if (mBA.Iter()==mBA.NbMaxIter()-1)
                mMapPatchesRasters.at(aScanA->NameImage()+"_to_"+aScanB->NameImage()).DIm().SetV(
                    aPatch.mLPatchesP[0]/SCANSCANSHOWPATCHES, -30); // hidden zbuffer
            #endif
            continue;
        }
        const cDataGenUnTypedIm<2> & aGenDImDist = aScanB->GetRasterDistance();

        // recheck if central point visible, TODO: remove, aPatch.mImVisible should be enought
        if (aScanB->IsVisible(aPGround))
        {
            cData1ImTLSPhgr  aData; // data that will be filled
            aData.mScanAName = aScanA->NameImage();
            aData.mScanBName = aScanB->NameImage();
            cPt2dr aPIm = aScanB->Ground2Image(aPGround); // extract the image  projection
            if (!aPIm.IsValid())
                continue;
            #ifdef TLSTLSEBUG
            std::cout<<" projection :"<<aPIm<<"\n";
            #endif
            tREAL8 aDist = Norm2(aPGround-aScanB->Center());
            if (aScanB->IsMaskedPoint(aPIm))
            {
                #ifdef TLSTLSEBUG
                std::cout<<" masked point\n";
                #endif
                #ifdef SCANSCANSHOWPATCHES
                if (mBA.Iter()==mBA.NbMaxIter()-1)
                    mMapPatchesRasters.at(aScanA->NameImage()+"_to_"+aScanB->NameImage()).DIm().SetV(
                        aPatch.mLPatchesP[0]/SCANSCANSHOWPATCHES, -10); // masked
                #endif
                continue;
            }
            //auto aInterpolB = aScanB->getNormalInterpolator(aPIm);
            if (aGenDImDist.InsideInterpolator(*mInterp,aPIm,1.0)
                && aScanB->isInsideNormalInterpolator(aPIm))  // is it sufficiently inside for each interpolators
            {
                auto aVGr = aGenDImDist.GetValueAndGradInterpol(*mInterp,aPIm); // works better than normal interp for gradient, why?

                tREAL8 aValIm = aVGr.first;   // value of first/central pixel in this image
                tREAL8 aResidual = aValIm-aDist;

                if ((fabs(aResidual)<std::max(aStatsMaxDist,mCurrDistThreshold*10))
                   )// &&(Scal(aNormalGndA,aNormalGndB)<aStatstNormalDiffMinCos)) //std::max(0.1,mThreshold*20)) // suppose that 10cm is always an error
                    mNbUsableObs++;

                if (fabs(aResidual)<fabs(aMinResidual))
                    aMinResidual = aResidual;
                //StdOut() << "UUU  " << ((cStdWeighterResidual*)&aWeighter)->SingleWOfResidual(std::vector<tREAL8>{aResidual})
                //         << " " << aWeighter->WeightOfResidual({aResidual})[0] << std::endl;
                aData.mW = aWeighter->WeightOfResidual({aResidual})[0];
                if (aData.mW==0.0)
                {
                    #ifdef TLSTLSEBUG
                    std::cout<<"removed W\n";
                    #endif
                    #ifdef SCANSCANSHOWPATCHES
                    if (mBA.Iter()==mBA.NbMaxIter()-1)
                        mMapPatchesRasters.at(aScanA->NameImage()+"_to_"+aScanB->NameImage()).DIm().SetV(
                            aPatch.mLPatchesP[0]/SCANSCANSHOWPATCHES, 10 + fabs(aResidual)); // rejected for residual
                    #endif
                    continue;
                }

                // compute plan only if dist is accepted, it takes a lot of time!
                const auto [aSz,aInterpN] = aScanB->getNormalInterpolator(aPIm);
                //auto aVGrFlou = aGenDImDist.GetValueAndGradInterpol(*aInterpN,aPIm);
                auto aBBox = cPixBox<2>::BoxWindow(ToI(aPIm), aSz/2);
                auto [aD,aS,aNormalGndB,aGr] = aScanB->getDistSigmaNormalPlanGrad(aPIm,aBBox);
                //std::cout<<"grad: "<<aVGr.second<<" "<<aVGrFlou.second<<" "<<aGr<<"\n";

                if (!aGr.IsValid()) //test all results
                    continue;
                if (!aNormalGndB.IsValid()) //test all results
                    continue;

                aVGr.second = aGr; // get grad from plan

                //cPt3dr aNormalInstrB = aScanB->Image2NormalInstr1Pt(aPIm);
                //cPt3dr aNormalGndB = aScanB->Pose().Rot().Value(aNormalInstrB);
                //std::cout<<"normal match: "<<aNormalGndB<<" "<<aNormalGndB__<<"   vs   "<<aNormalGndA<<"\n";

                aData.mVGr = { aVGr };
            #ifdef TLSTLSEBUG
                std::cout<<aPIm<<" GetValueAndGradInterpol: "<<aVGr.first<<" "<<aVGr.second.x()*1940<<" "<<aVGr.second.y()*1940<<"\n";
            #endif

                tREAL8 aNormalDiffAngle = acos(Scal(aNormalGndA,aNormalGndB)) * 180 / M_PI;
                //std::cout<<"Normals: "<<aNormalGndA<<" "<<aNormalGndB<<" => "<<aNormalDiffAngle<<"deg\n";
                tREAL8 aWFactorAngle = mWeighterAngle->WeightOfResidual({aNormalDiffAngle})[0];
                aData.mW *=  aWFactorAngle;
                if (aWFactorAngle==0.0)
                {
                    #ifdef TLSTLSEBUG
                    std::cout<<"Removed "<<aPatch.mLPatchesP[0]<<" due to normals: "<<aNormalGndA<<" "<<aNormalGndB
                             <<" "<<acos(Scal(aNormalGndA,aNormalGndB))*180/M_PI<<"deg\n";
                    #endif
                    #ifdef SCANSCANSHOWPATCHES
                    if (mBA.Iter()==mBA.NbMaxIter()-1)
                        mMapPatchesRasters.at(aScanA->NameImage()+"_to_"+aScanB->NameImage()).DIm().SetV(
                            aPatch.mLPatchesP[0]/SCANSCANSHOWPATCHES, -1000 - acos(Scal(aNormalGndA,aNormalGndB))*180/M_PI); // rejected for normal
                    #endif
                    continue;
                }
                #ifdef TLSTLSEBUG
                std::cout<<"Patch "<<aPatch.mLPatchesP[0]<<" accepted. Normals: "<<aNormalGndA<<" "<<aNormalGndB
                         <<" "<<acos(Scal(aNormalGndA,aNormalGndB))*180/M_PI<<"deg\n";
                #endif
                #ifdef SCANSCANSHOWPATCHES
                if (mBA.Iter()==mBA.NbMaxIter()-1)
                    mMapPatchesRasters.at(aScanA->NameImage()+"_to_"+aScanB->NameImage()).DIm().SetV(
                        aPatch.mLPatchesP[0]/SCANSCANSHOWPATCHES, aResidual); // accepted, give residual
                #endif
                aAvgRes.Add(1.0,fabs(aResidual));  // compute std deviation
                aVData.push_back(aData); // memorize the data for this image
            } else {
                #ifdef TLSTLSEBUG
                std::cout<<" not in interpolator\n";
                #endif
                #ifdef SCANSCANSHOWPATCHES
                                if (mBA.Iter()==mBA.NbMaxIter()-1)
                                    mMapPatchesRasters.at(aScanA->NameImage()+"_to_"+aScanB->NameImage()).DIm().SetV(
                                        aPatch.mLPatchesP[0]/SCANSCANSHOWPATCHES, -40); // not in interpolator
                #endif
            }
        } else {
            #ifdef TLSTLSEBUG
            std::cout<<" not visible\n";
            #endif
            #ifdef SCANSCANSHOWPATCHES
            if (mBA.Iter()==mBA.NbMaxIter()-1)
                mMapPatchesRasters.at(aScanA->NameImage()+"_to_"+aScanB->NameImage()).DIm().SetV(
                    aPatch.mLPatchesP[0]/SCANSCANSHOWPATCHES, -20); // not visible
            #endif
        }
    }

    // if less than 1 scan to: nothing valuable to do
    if (aVData.size()<1) return NAN;

    mNbUsedPoints++;
    mNbUsedObs+=aVData.size();

    // accumlulate for computing average of deviation
    // mLastResidual.Add(1.0,  (aStdDev.StdDev(1e-5) *aVData.size()) / (aVData.size()-1.0));
    // mLastResidual.Add(1.0,  (aStdDev.StdDev(1e-5) ) );
    mLastResidual.Add(aVData.size(),  Square(aAvgRes.Average() ) );

    AddPatchDist(aPGround,aVData);

    for (auto & aData: aVData)
    {
        auto aCplId = std::pair(aData.mScanAName,aData.mScanBName);
        if (mMapNbUsedPatches.count(aCplId)==0)
            mMapNbUsedPatches[aCplId] = 1;
        else
            mMapNbUsedPatches[aCplId]++;
    }

    return aMinResidual;
}


void cBA_TLS_TLS::AddPatchDist
    (const cPt3dr & aPGround,
     const std::vector<cData1ImTLSPhgr> &aVData
     )
{
    // read the solver now, because was not initialized at creation
    cResolSysNonLinear<tREAL8> *  aSys = mBA.Sys();
    // parse the data of the patch
    for (const auto & aData : aVData)
    {
        std::vector<int>       aVIndUk;
        std::vector<tREAL8>    aVObs;
        SetVUkVObs (aPGround,&aVIndUk,aVObs,aData,0);
        aSys->CalcAndAddObs(mEq, aVIndUk, aVObs, aData.mW);
    }
}

//-------------------------------------

cBA_TLS_PhotoTieP::cBA_TLS_PhotoTieP(cPhotogrammetricProject *aPhProj, cMMVII_BundleAdj *aBA, const std::string &aPatScan,
                                     double aSigma, const cPt2dr &aThresholdDistInitFinal,
                                     const std::vector<std::string> & aInterpD, const cWeighterParam &aWParamD):
    cBA_TLS_base(aPhProj, *aBA, aPatScan, aSigma, aInterpD),
    mDistThreshold(aThresholdDistInitFinal.x(),aThresholdDistInitFinal.y()), mWParamDist(aWParamD)
{
    mEq = EqEqTLS_PhotoTieP(true,1,true);
}

/// destuctor, free interopaltor, calculator ....
cBA_TLS_PhotoTieP::~cBA_TLS_PhotoTieP()
{
}

void cBA_TLS_PhotoTieP::UpdateWeightersMap()
{
    mCurrDistThreshold = mDistThreshold.GetThreshold(mBA.Iter(), mBA.NbMaxIter());
    for (auto & aScanDataB: mVScans)
    {
        auto &aScanB = aScanDataB.mLidarRaster;
        mDistWeightersMap[aScanB->NameImage()].reset(
            mWParamDist.MakeWeighter(mCurrDistThreshold, mSigmaFactor*aScanB->Sigma())
        );
    }

    std::cout<<"CurrDistThreshold="<<mCurrDistThreshold<<"\n";

#ifdef SCANTIEPSHOWPATCHES
    if (mBA.Iter()==mBA.NbMaxIter()-1)
    {
        for (const auto& aCam : mBA.VSCPC())
        {
            if (dynamic_cast<cTLS*>(aCam))
                continue; // do not project to other TLS
            for (const auto& aScanB : mVScans)
            {
                mMapPatchesRasters.try_emplace(aCam->NameImage()+"_to_"+aScanB.mLidarRaster->NameImage(),
                                               aScanB.mLidarRaster->InternalCalib()->SzPix()/SCANTIEPSHOWPATCHES + cPt2di(1,1),
                                               nullptr,eModeInitImage::eMIA_Null);
                auto & aPatchRaster = mMapPatchesRasters.at(aCam->NameImage()+"_to_"+aScanB.mLidarRaster->NameImage()).DIm();
                for (int y=0; y<aPatchRaster.SzY();++y)
                    for (int x=0; x<aPatchRaster.SzX();++x)
                        aPatchRaster.SetV({x,y}, 999);
                mMapPatchesRastersUsed[aScanB.mLidarRaster->NameImage()+"_to_"+aCam->NameImage()] = false;

                mMapPatchesRasters.try_emplace(aScanB.mLidarRaster->NameImage()+"_to_"+aCam->NameImage(),
                                               aCam->InternalCalib()->SzPix()/SCANTIEPSHOWPATCHES + cPt2di(1,1),
                                               nullptr,eModeInitImage::eMIA_Null);
                auto & aPatchRaster2 = mMapPatchesRasters.at(aScanB.mLidarRaster->NameImage()+"_to_"+aCam->NameImage()).DIm();
                for (int y=0; y<aPatchRaster2.SzY();++y)
                    for (int x=0; x<aPatchRaster2.SzX();++x)
                        aPatchRaster2.SetV({x,y}, 999);
                mMapPatchesRastersUsed[aScanB.mLidarRaster->NameImage()+"_to_"+aCam->NameImage()] = false;
            }
        }
    }
#endif
}


void cBA_TLS_PhotoTieP::ShowStats()
{
    StdOut() << Color::argument << " *[TLS-PhotoTieP]: " << Color::end
             << Color::descr << " Weighted="  << Color::end << mWeightedRes.Average(-1)
             << Color::descr << " NbObs=" << Color::end  << mWeightedRes.Nb()
             << " " << 100.*mWeightedRes.Nb()/mNbUsableObs<<"%"
             << "\n";
        ;

#ifdef SCANTIEPSHOWPATCHES
    if (mBA.Iter()==mBA.NbMaxIter()-1)
    {
        for (const auto& [aCpl, aIm] : mMapPatchesRasters)
        {
            std::string aPath = mPhProj->DirVisuAppli() + "Patches_iter_" + ToStr(mBA.Iter()) + "_" + aCpl + ".tif";
            if (mMapPatchesRastersUsed[aCpl])
            {
                cIm2D<tREAL4> aZoomed = aIm.EnlargeInt(SCANTIEPSHOWPATCHES);
                aZoomed.DIm().ToFile(aPath, {"COMPRESS=DEFLATE"});
                std::cout<<aPath<<" "<<aZoomed.DIm().Sz();
            } else {
                RemoveFile(aPath,SVP::Yes);
            }
        }
    }
#endif

    mWeightedRes.Reset();
    mNbUsableObs=0;
}

//#define SCANTIEPBUG
void cBA_TLS_PhotoTieP::AddObs(cSetIORSNL_SameTmp<tREAL8> &aStrSubst, const cPt3dr & aTiePGround, const cPt3dr & aAvgCamDir, const std::vector<cSensorImage *>& aVSensTieP, bool aVerbose)
{
    // read the solver now, because was not initialized at creation
    cResolSysNonLinear<tREAL8> *  aSys = mBA.Sys();

    tREAL8 aStatsMaxDist = 0.2;
    cWeightAv<tREAL8>   aAvgRes;    // compute average residual
    tREAL8 aMinResidual = INFINITY;

    for (auto & aBAData: mVScans)
    {
        auto aScanB = aBAData.mLidarRaster;
        auto & aWeighter = mDistWeightersMap.at(aScanB->NameImage());

#ifdef SCANTIEPBUG
        std::cout<<"On scan B "<<aScanB->NameImage()<<": ";
#endif
        const cDataGenUnTypedIm<2> & aGenDImDist = aScanB->GetRasterDistance();

        if (aScanB->IsVisible(aTiePGround))
        {
            cPt2dr aPIm = aScanB->Ground2Image(aTiePGround); // extract the image  projection
            if (!aPIm.IsValid())
                continue;
    #ifdef SCANTIEPBUG
            std::cout<<" projection :"<<aPIm<<"\n";
    #endif
            tREAL8 aDist = Norm2(aTiePGround-aScanB->Center());
            if (aScanB->IsMaskedPoint(aPIm))
            {
    #ifdef SCANTIEPBUG
                std::cout<<" masked point\n";
    #endif
                continue;
            }

            if (aGenDImDist.InsideInterpolator(*mInterp,aPIm,1.0)
                && aScanB->isInsideNormalInterpolator(aPIm))  // is it sufficiently inside for each interpolators
            {
                auto aVGr = aGenDImDist.GetValueAndGradInterpol(*mInterp,aPIm); // works better than normal interp for gradient, why?

                tREAL8 aValIm = aVGr.first;   // value of first/central pixel in this image
                tREAL8 aResidual = aValIm-aDist;

                if ((fabs(aResidual)<std::max(aStatsMaxDist,mCurrDistThreshold*10))
                    )// &&(Scal(aNormalGndA,aNormalGndB)<aStatstNormalDiffMinCos)) //std::max(0.1,mThreshold*20)) // suppose that 10cm is always an error
                    mNbUsableObs++;

                if (fabs(aResidual)<fabs(aMinResidual))
                    aMinResidual = aResidual;
                //StdOut() << "UUU  " << ((cStdWeighterResidual*)&aWeighter)->SingleWOfResidual(std::vector<tREAL8>{aResidual})
                //         << " " << aWeighter->WeightOfResidual({aResidual})[0] << std::endl;
                double aWeight = aWeighter->WeightOfResidual({aResidual})[0];
                if (aWeight==0.0)
                {
        #ifdef SCANTIEPBUG
                    std::cout<<"removed W, res="<<aResidual<<"\n";
        #endif
                    continue;
                }

                // compute plan only if dist is accepted, it takes a lot of time!
                const auto [aSz,aInterpN] = aScanB->getNormalInterpolator(aPIm);
                //auto aVGrFlou = aGenDImDist.GetValueAndGradInterpol(*aInterpN,aPIm);
                auto aBBox = cPixBox<2>::BoxWindow(ToI(aPIm), aSz/2);
                if (aVerbose)
                {
                    std::cout<<"On scan B "<<aScanB->NameImage()<<": ";
                    std::cout<<"Grad from plan: "<<aPIm<<"   box="<<aBBox<<"\n";
                }
                auto [aD,aS,aNormalGndB,aGr] = aScanB->getDistSigmaNormalPlanGrad(aPIm,aBBox,aVerbose);

                if (Norm2(aGr)>1)//debug
                    aVerbose = true;
                //std::cout<<"grad: "<<aVGr.second<<" "<<aVGrFlou.second<<" "<<aGr<<"\n";
                if (aVerbose)
                {
                    std::cout<<"PtGnd: "<<aTiePGround<<"  Scan: "<<aScanB->Center()
                              <<"  Dist: "<<aVGr.first<<"  Grad: "<<aVGr.second
                              <<"  aNormalGndB: "<<aNormalGndB<<"  aAvgCamDir: "<<aAvgCamDir
                              <<"  Scal(aNormalGndB, aAvgCamDir)="<<Scal(aNormalGndB, aAvgCamDir)
                              <<"  Res: "<<aResidual<<"  Weight: "<<aWeight<<"\n";
                }
                if (!aGr.IsValid()) //test all results
                    continue;
                if (!aNormalGndB.IsValid()) //test all results
                    continue;
                aVGr.second = aGr; // get grad from plan

                //check that avr cam dir is opposite to scan normal dir
                if (Scal(aNormalGndB, aAvgCamDir)>=0.)
                {
        #ifdef SCANTIEPBUG
                            std::cout<<"remove N\n";
        #endif
                    continue;
                }
#ifdef SCANTIEPSHOWPATCHES
                if (mBA.Iter()==mBA.NbMaxIter()-1)

                    for (auto &aSens:aVSensTieP)
                    {
                        std::string aCpl = aSens->NameImage()+"_to_"+aScanB->NameImage();
                        std::cout<<aCpl<<" "<<aPIm<<" "<<aResidual<<"\n";
                        mMapPatchesRasters.at(aCpl).DIm().SetV(
                            ToI(aPIm/(double)SCANTIEPSHOWPATCHES), aResidual); // accepted, give residual
                        mMapPatchesRastersUsed[aCpl] = true;

                        aCpl = aScanB->NameImage()+"_to_"+aSens->NameImage();
                        auto aPIm2 = aSens->Ground2Image(aTiePGround);
                        std::cout<<aCpl<<" "<<aPIm2<<"\n";
                        mMapPatchesRasters.at(aCpl).DIm().SetV(
                            ToI(aPIm2/(double)SCANTIEPSHOWPATCHES), aResidual); // accepted, give residual
                        mMapPatchesRastersUsed[aCpl] = true;
                    }
#endif
#ifdef SCANTIEPBUG
                std::cout<<" used\n";
#endif
                mWeightedRes.Add(aWeight,fabs(aResidual));
                std::vector<int>       aVIndUk;
                std::vector<tREAL8>    aVObs;
                SetVUkVObs (aTiePGround,aScanB,&aVIndUk,aVObs,aVGr.first, aVGr.second);



                aSys->R_AddEq2Subst(aStrSubst,mEq,aVIndUk,aVObs,aWeight,aVerbose);
            }
        }
    }
}


void cBA_TLS_PhotoTieP::SetVUkVObs
    (const cPt3dr&           aTiePGround,
     cTLS *          aScanB,
     std::vector<int> *      aVIndUk,
     std::vector<tREAL8> &   aVObs,
     tREAL8                  aDist,
     cPt2dr &                aGrad)
{
    // here there is a tie point and a scan named scanB
    cPt3dr aPScanB0 = aScanB->Pt_W2L(aTiePGround);  // coordinate of point in image system
    tProjImAndGrad aPImGr = aScanB->InternalCalib()->DiffGround2Im(aPScanB0); // compute proj & gradient

    // Vector of indexes of unknwons
    if (aVIndUk)
    {
        aVIndUk->push_back(-1); // Temp Tie point
        aVIndUk->push_back(-2);
        aVIndUk->push_back(-3);
        aScanB->PushIndexes(*aVIndUk);       // add the unknowns [C,R] of scan B
    }

    // vector that will contain values of observation at this steptranspose for scan
    aScanB->Pose_WU().PushObs(aVObs,true);  // true because we transpose: we use W->C, which is the transposition of IJK : C->W

    aPScanB0.PushInStdVector(aVObs);

    aPImGr.mGradI.PushInStdVector(aVObs);  // Grad Proj/PCam
    aPImGr.mGradJ.PushInStdVector(aVObs);

    aVObs.push_back(aDist);
    aGrad.PushInStdVector(aVObs);
}




};
