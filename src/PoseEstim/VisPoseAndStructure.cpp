#include "VisPoseAndStructure.h"
#include "MMVII_PlyExport.h"
#include "MMVII_Topo.h"
#include "MMVII_TLS.h"

/**
   \file VisPoseAndStructure.cpp

   \brief Visualise a set of poses and the sparse 3D structure

*/

namespace MMVII
{




cAppli_VisuPoseStr3D::cAppli_VisuPoseStr3D(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec) :
    cMMVII_Appli    (aVArgs,aSpec),
    mPhProj         (*this),
    mErrProjMax     (10.0),
    mCamScale       (0.1), /// replaced by mEstimmLengthPyrCam
    mTLSCloudDezoom (0),
    mOutfile        ("VisSFM_${ori}_${features}.ply"),
    mBinary         (true),
    mWithRGB        (true),
    mWithAvgRGB     (false),
    mTopoLineSpacing(0.05),
    mWithIntermediate (false)
{
}

cCollecSpecArg2007 & cAppli_VisuPoseStr3D::ArgObl(cCollecSpecArg2007 & anArgObl)
{
    return anArgObl
           << Arg2007(mPatImIn,"Pattern/file of images",{{eTA2007::MPatFile,"0"},{eTA2007::FileDirProj}})
           << mPhProj.DPOrient().ArgDirInMand("Input orientation (Sfm)")
        ;
}

cCollecSpecArg2007 & cAppli_VisuPoseStr3D::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
    return    anArgOpt

            << cHeaderSectionArg("Pose visualisation")
           << AOpt2007(mCamScale,"CamScale","Scale camera frustum",{eTA2007::HDV})
           << AOpt2007(mEstimLengthPyrCam,"ELPFD","Param for estimate lenght pyram from depth",{eTA2007::HDV})

           << cHeaderSectionArg("Point cloud")
           << AOpt2007(mErrProjMax,"ErrMax","Outlier threshold",{eTA2007::HDV})
           << mPhProj.DPMulTieP().ArgDirInOpt("","Input features (multiple tie-points format)")
           << mPhProj.DPGndPt2D().ArgDirInOpt("","Input features (image measurements format)")
           << AOpt2007(mWithRGB,"RGB","Output colored pointcloud",{eTA2007::HDV})
           << AOpt2007(mWithAvgRGB,"AvgRGB","RGB values averaged over all images",{eTA2007::Tuning,eTA2007::HDV})
           << AOpt2007(mTLSCloudDezoom,"TLScloudDezoom","Add TLS point clouds with DeZoom (0 for no points)",{eTA2007::HDV})
           << mPhProj.DPGndPt3D().ArgDirInOpt("GCP3D", "Ground points")
           << mPhProj.DPTopoMes().ArgDirInOpt("Topo", "Topo observations")
           << AOpt2007(mTopoLineSpacing, "TopoLineSpacing", "Spacing between points for the topo lines")

           << cHeaderSectionArg("Output control")
           << AOpt2007(mOutfile,"Outfile","Output filename",{eTA2007::HDV})
           << AOpt2007(mBinary,"Bin","Output in binary format",{eTA2007::HDV})
           << AOpt2007(mWithIntermediate,"WithIntermediate","Output Ply for each intermediate Ori from OriBundleAdj, named OriIn_XXXX",{eTA2007::HDV})
         ;
}




std::vector<cOneHelpSampleCmp>  cAppli_VisuPoseStr3D::Samples() const
{
    return {

            cOneHelpSampleCmp::Header("Examples with Ramses data set"),

            {
                 "MMVII VisuPose3D  \".*JPG\" Adjust InMulTieP=V1Dense"
            },
            {
                 "MMVII VisuPose3D  \".*JPG\" Adjust InMulTieP=V1Dense ELPFD=[0.1,0.2] ",
                {
                  "Cam scale : 1st auto, 2nd fix estim parameter"
                }
            },

            cOneHelpSampleCmp::Header("Examples with niche data set"),
            {
                "MMVII VisuPose3D \".*JPG\" GlobDist InMulTieP=V1 CamScale=0.02",
                {
                  "Cam scale is \"hard fixed\""
                }
            }

    };
}

bool cAppli_VisuPoseStr3D::AcceptEmptySet(int aK) const
{
    return aK == 0;
}

void cAppli_VisuPoseStr3D::HandleGCP2D(
    cPlyVertices& aPlyverts,
    const std::vector<cSensorImage *>& aVSens, 
    const std::vector<std::string>& aVNames
)
{
    ASSERT_SORTED(aVNames);
 
    if (!mPhProj.DPGndPt2D().DirInIsInit()) return;

    cMemoryInterfImportHom aMIIH;
    for (size_t aK1 = 0; aK1 < aVNames.size() - 1; aK1++)
    {
        cSetMesPtOf1Im * aSetM1 = mPhProj.RemanentLoadMeasureIm(aVNames[aK1]);            
        if (!aSetM1) continue;
        
        for (size_t aK2 = aK1 + 1; aK2 < aVNames.size(); aK2++)
        {
            cSetMesPtOf1Im * aSetM2 = mPhProj.RemanentLoadMeasureIm(aVNames[aK2]);
            if (!aSetM2) continue;

            cSetHomogCpleIm aCpleH;
            aCpleH.AddPairSet(*aSetM1, *aSetM2);
            
            if (aCpleH.NbH() > 0)
                aMIIH.Add(aCpleH, aVNames[aK1], aVNames[aK2]);
        }
    }

    cComputeMergeMulTieP aGCPs(aVNames, &aMIIH);

    for (auto & aPair : aGCPs.Pts()) {
        MakePGround(aPair, aVSens);
    }

    for (auto const &points : aGCPs.Pts()) 
    {
        for (auto const &point : Val(points).mVPGround)
        {
            aPlyverts.Draw3DCrossAsVert(point, {1., 0.2, 0.2}, mCamScale * 3, 0.01);
        }
    }
}

void cAppli_VisuPoseStr3D::HandleGCP3D(
    cPlyVertices& aPlyverts
)
{
    MMVII_INTERNAL_ASSERT_User(
        !mPhProj.DPTopoMes().DirInIsInit() || mPhProj.DPGndPt3D().DirInIsInit(),
        eTyUEr::eBadOptParam,
        "GCP3D named argument is required when Topo is specified"
    );

    if (!mPhProj.DPGndPt3D().DirInIsInit()) return;

    cSetMesGndPt aSetMes;
    mPhProj.LoadGCP3D(aSetMes);

    for (auto & aMesGCP: aSetMes.MesGCP())
    {
        aPlyverts.Draw3DPlusAsVert(aMesGCP.mPt, {0.,0.2,1.}, mCamScale * 3, 0.01);
    }

    if (!mPhProj.DPTopoMes().DirInIsInit()) return;

    cBA_Topo aBA_Topo(&mPhProj,nullptr);
    aBA_Topo.AddPointsFromDataToGCP(&mPhProj);

    for (auto &aObsSet: aBA_Topo.getAllObsSets())
    {
        for (auto &aObs: aObsSet->getAllObs())
        {
            if (aObs->getPointNames().size()<2)
                continue;
            const auto & aPtFrom = aSetMes.MesGCPOfName(aObs->getPointNames()[0]).mPt;
            const auto & aPtTo = aSetMes.MesGCPOfName(aObs->getPointNames()[1]).mPt;

            cPt3dr aColor = {0.,1.,0.5};

            switch (aObs->getType()) {
            case eTopoObsType::eDH:
            case eTopoObsType::eDX:
            case eTopoObsType::eDY:
            case eTopoObsType::eDZ:
            case eTopoObsType::eDist:
            case eTopoObsType::eHz:
            case eTopoObsType::eZen:
                aColor = {1.,0.,0.5};
                break;
            case eTopoObsType::eNbVals:
                MMVII_INTERNAL_ASSERT_User(false,eTyUEr::eBadEnum,"Error unknown topo mes type for: "+aObs->toString());
            }
            aPlyverts.AddLine(aPtFrom, aPtTo, aColor);
        }
    }
}

int cAppli_VisuPoseStr3D::Exe()
{
    mPhProj.FinishInit();

    std::string aDirOriBase = UpDir(mPhProj.DPOrient().FullDirIn());
    std::vector<std::string> aVOri = {mPhProj.DPOrient().DirIn()};
    if (mWithIntermediate)
    {
        tNameSelector   aSelect = AllocRegex(mPhProj.DPOrient().DirIn()+"_....");
        aVOri = GetSubDirFromDir(aDirOriBase, aSelect);
        StdOut()<<"Work on "<<aVOri.size()<<" Ori.\n";
    }

  for (auto & aOri: aVOri)
  {
    mPhProj.DPOrient().SetDirIn(aDirOriBase + aOri);
    if (!IsInit(&mOutfile))
        mOutfile =  mPhProj.DirVisuAppli() +
                     ("VisuPose3D_"+mPhProj.DPOrient().DirIn()+
                    (mPhProj.DPMulTieP().DirInIsInit() ? "_"+mPhProj.DPMulTieP().DirIn() :
                     mPhProj.DPGndPt2D().DirInIsInit() ? "_"+mPhProj.DPGndPt2D().DirIn() : "")  +".ply");

    // vector of all image names
    std::vector<std::string> aVNames;
    // cameras
    std::vector<cSensorImage *> aVSens ;

    // read names and cameras; skip images without an orientation
    cAutoTimerSegm  aATS(TimeSegm(),"READ CAMERAS");
    for (const auto & aIm : VectMainSet(0))
    {
        cSensorImage* aSens = mPhProj.ReadSensor(aIm,true,true);
        if (aSens)
        {
            aVNames.push_back(aIm);
            aVSens.push_back(aSens);
        }
        else StdOut() << "Image " << aIm << " has no orientation" << std::endl;
    }
    // sort images alphbetically (and aVSens accordingly) for AllocStdFromMTPFromFolder
    Sort2VectFirstOne(aVNames,aVSens);
    
    // read the tie points
    TimeSegm().SetIndex("READ TIE-POINTS");
    std::unique_ptr<cComputeMergeMulTieP> aTPts(nullptr);
    if (mPhProj.DPMulTieP().DirInIsInit())
    {
        aTPts = std::unique_ptr<cComputeMergeMulTieP>(
                AllocStdFromMTPFromFolder(
                    mPhProj.DPMulTieP().DirIn(),aVNames,mPhProj,true,eTriBool::True,true)
        );
    }
    else if (mPhProj.DPGndPt2D().DirInIsInit())
    {
        // aVNames is already sorted (Sort2VectFirstOne above)
        cMemoryInterfImportHom aMIIH;
        for (size_t aK1=0; aK1<aVNames.size(); aK1++)
        {
            cSetMesPtOf1Im * aSetM1 = mPhProj.RemanentLoadMeasureIm(aVNames[aK1]);
            if (!aSetM1) continue;
            for (size_t aK2=aK1+1; aK2<aVNames.size(); aK2++)
            {
                cSetMesPtOf1Im * aSetM2 = mPhProj.RemanentLoadMeasureIm(aVNames[aK2]);
                if (!aSetM2) continue;
                cSetHomogCpleIm aCpleH;
                aCpleH.AddPairSet(*aSetM1,*aSetM2);
                if (aCpleH.NbH() > 0)
                aMIIH.Add(aCpleH,aVNames[aK1],aVNames[aK2]);
            }
        }
        aTPts = std::make_unique<cComputeMergeMulTieP>(aVNames,&aMIIH);
    }
    
    // intersect in 3d
    TimeSegm().SetIndex("INTERSECT 3D TIE-POINTS");
    if (aTPts)
     {
        std::vector<tREAL8> aVDist;
        for (auto & aPair : aTPts->Pts())
        {
            MakePGroundOf1Pair(aPair,aVSens,&aVDist);
        }

        if (! aVDist.empty() && (!IsInit(&mCamScale)))
        {
            mCamScale = mEstimLengthPyrCam.mMult * NC_KthVal(aVDist,mEstimLengthPyrCam.mProp);
            StdOut()  << "Camera scal fixed to " << mCamScale << "\n";

            StdOut() << "EPFL " <<  mEstimLengthPyrCam.mMult << " " << mEstimLengthPyrCam.mProp << "\n";
        }
       // StdOut()  << " VDIST-SZ=" << aVDist.size() << " CS=" << mCamScale << "\n";
    }


    std::string aPrintRGB = (mWithRGB) ? "+RGB": "";
    std::string aPrintPT3D = "ADD 3D PTS";
    std::string aPrintCAM = "+CAMERAS";
    std::string aPrintPtsRGBCam = aPrintPT3D + aPrintRGB + aPrintCAM;
    TimeSegm().SetIndex(aPrintPtsRGBCam);

    cPlyVertices aPlyverts;

    if (aTPts)
    {
        cPlyExportTiePoints aExpTieP(mErrProjMax,mWithRGB,mWithAvgRGB);
        aExpTieP.AddTiePoints(aPlyverts,*aTPts,aVSens);
    }

    HandleGCP2D(aPlyverts, aVSens, aVNames);
    HandleGCP3D(aPlyverts);

    if (mCamScale>0)
    {
        cPlyExportCamGeom aExpCamGeom(mCamScale);
        aExpCamGeom.AddCameras(aPlyverts,aVSens);
    }

    double aCurrHue = 0.;

    if (mTLSCloudDezoom>0)
        for (auto &aSens : aVSens)
        {
            cTLS* aScan = dynamic_cast<cTLS*>(aSens);
            if (aScan)
            {
                AddPointCould(aPlyverts, aScan, mTLSCloudDezoom, getNextColor(aCurrHue));
            }
        }

    aPlyverts.ToPly(mOutfile, mBinary);

  }
    return EXIT_SUCCESS;
}


tMMVII_UnikPApli Alloc_VisuPoseStr3D(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
    return tMMVII_UnikPApli(new cAppli_VisuPoseStr3D(aVArgs,aSpec));
}

cSpecMMVII_Appli  TheSpec_VisuPoseStr3D
    (
        "VisuPose3D",
        Alloc_VisuPoseStr3D,
        "Create PLY with poses and 3D structure",
        {eApF::Ori},
        {eApDT::Ori},
        {eApDT::Orient},
        __FILE__
        );

}; // namespace MMVII
