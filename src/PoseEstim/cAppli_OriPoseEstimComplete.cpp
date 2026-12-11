#include "cMMVII_Appli.h"
#include "MMVII_PCSens.h"
#include "MMVII_Geom3D.h"
#include "MMVII_BundleAdj.h"
#include "MMVII_MeasuresIm.h"
#include "MMVII_TplHeap.h"
#include "MMVII_DeclareAllCmd.h"

namespace MMVII
{



/* ==================================================== */
/*                                                      */
/*          cAppli_OriPoseEstimComplete                 */
/*                                                      */
/* ==================================================== */

/*  Principle of the command : the images are split in A (already oriented in the input orientation)
 *  and B (to orient). Multiple tie-points seen by >=2 images of A are triangulated. Then, incrementally,
 *  the image of B having the highest number of 2D-3D correspondences is oriented by space resection
 *  (Ransac + robust refinement); once oriented, it allows to triangulate new points, which
 *  increases the counters of the remaining images, and so on until no image can be oriented.
 *  The poses of A are never modified, and the calibrations are frozen.
 */

// Put "small" local struct  not exported in a namespace to avoid possible clash if name used outside
namespace  struct_cAppli_OriPoseEstimComplete{

/**  One multiple tie-point : access to its observations and, when computed, its 3D position */
struct cPtMulComplete
{
    const tPairTiePMult *  mPair;    ///< config + image points
    int                    mKPt;     ///< rank of the point in the config
    cPt3dr                 m3D;      ///< 3D point, in the frame of the oriented images
    bool                   mHas3D;   ///< true once m3D has been successfully computed
};

/**  State of one image to orient (set B); it is also the element of the priority heap */
struct cImToOrient
{
    /// ePending : candidate for resection; eFailed : resection failed, waits for more points; eDone : oriented
    enum class eState {ePending,eFailed,eDone};

    int                              mKIm;       ///< index in the vector of names
    int                              mNb3D;      ///< number of 2D-3D correspondences available
    int                              mHeapIndex; ///< index in the heap
    int                              mNbAtFail;  ///< number of correspondences when the last resection failed
    eState                           mState;
    std::vector<std::pair<int,int>>  mObs;       ///< (index of point, rank of the image in the config)
};

/// Comparator : the image having the highest number of 3D-2D correspondences is the "lowest" in the heap
struct cCmpImToOrient
{
    bool operator ()(const cImToOrient * aI1,const cImToOrient * aI2) const {return aI1->mNb3D > aI2->mNb3D;}
};

/// Accessors required by cIndexedHeap to store, in each element, its current position in the heap
struct cIndexImToOrient
{
    static void SetIndex(cImToOrient * aIm,tINT4 anInd) {aIm->mHeapIndex = anInd;}
    static int  GetIndex(const cImToOrient * aIm) {return aIm->mHeapIndex;}
};
} //  namespace  struct_cAppli_OriPoseEstimComplete

using namespace  struct_cAppli_OriPoseEstimComplete;

/// Command orienting incrementally a set of images B from an already oriented set A, using multiple tie-points
class cAppli_OriPoseEstimComplete : public cMMVII_Appli
{
     public :
        typedef cIndexedHeap<cImToOrient*,cCmpImToOrient,cIndexImToOrient>  tHeap;

        cAppli_OriPoseEstimComplete(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli &);
        int Exe() override;
        cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override;
        cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override;
         std::vector<cOneHelpSampleCmp>  Samples() const override;

     private :
        /// Try to compute the 3D point from the oriented images; true if success
        bool  Triangulate(cPtMulComplete &) const;
        /// Point is now known in 3D : increment counter of images to orient and update heap
        void  Update3DPoint(const cPtMulComplete &);
        /// Update the heap after modification of mNb3D (or push if allowed)
        void  UpdateHeap(cImToOrient &);
        /// Try to orient an image, return the camera (to be owned by caller) or nullptr in case of failure
        cSensorCamPC * ResectionOneIm(const cImToOrient &);
        /// Iterative robust (weighted, with rejection) refinement of the pose, calibration frozen; return the last rejection threshold
        tREAL8 RobustRefinePose(cSensorCamPC &,const cSet2D3D &) const;
        /// Orientation of an image succeeded : triangulate new points
        void  AddOrientedIm(cImToOrient &,cSensorCamPC *);

        std::string              mSpecIm;        ///< pattern/file of all images (A and B)
        cPhotogrammetricProject  mPhProj;

        int                      mMinNbPts;      ///< minimal number of 3D-2D for a resection
        tREAL8                   mMaxResTri;     ///< max residual (pixel) for accepting a triangulation
        tREAL8                   mMinAngle;      ///< min angle (radian) between bundles for triangulation
        int                      mNbTriplets;    ///< number of triplet in Ransac
        int                      mNbIterBundle;  ///< number of iteration for final refinement
        tREAL8                   mMaxMedErr;     ///< max median residual after Ransac
        bool                     mErrIfNotOri;   ///< if true error when some images are not oriented, else warning
        std::string              mNameSetOri;    ///< name of output set of oriented images
        std::string              mNameSetNotOri; ///< name of output set of images that could not be oriented
        bool                     mShow;          ///< print progress

        std::vector<std::string>                       mVNames;   ///< sorted names of images, same order as in MulTieP
        std::vector<cSensorCamPC*>                     mVSens;    ///< null when not oriented
        std::vector<std::unique_ptr<cSensorCamPC>>     mVOwned;   ///< cameras computed here
        std::vector<cImToOrient>                       mVIms;     ///< state of all images (A are already eDone)
        std::vector<cPtMulComplete>                    mVPts;     ///< all the multiple points of all configs
        std::unique_ptr<tHeap>                         mHeap;     ///< images to orient, best candidate first
};

cAppli_OriPoseEstimComplete::cAppli_OriPoseEstimComplete
(
     const std::vector<std::string> &  aVArgs,
     const cSpecMMVII_Appli & aSpec
) :
     cMMVII_Appli   (aVArgs,aSpec),
     mPhProj        (*this),
     mMinNbPts      (20),
     mMaxResTri     (3.0),
     mMinAngle      (0.02),
     mNbTriplets    (500),
     mNbIterBundle  (6),
     mMaxMedErr     (10.0),
     mErrIfNotOri   (false),
     mNameSetOri    ("SetImOriented.xml"),
     mNameSetNotOri ("SetImNotOriented.xml"),
     mShow          (true)
{
}

cCollecSpecArg2007 & cAppli_OriPoseEstimComplete::ArgObl(cCollecSpecArg2007 & anArgObl)
{
      return anArgObl
              << Arg2007(mSpecIm,"Pattern/file for images (oriented ones = A, others = B to orient)",{{eTA2007::MPatFile,"0"},{eTA2007::FileDirProj}})
              <<  mPhProj.DPOrient().ArgDirInMand("Input orientation : poses of A, calibration of A and B")
              <<  mPhProj.DPMulTieP().ArgDirInMand()
              <<  mPhProj.DPOrient().ArgDirOutMand("Output orientation : A and oriented images of B")
           ;
}

cCollecSpecArg2007 & cAppli_OriPoseEstimComplete::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
    return    anArgOpt

           << cHeaderSectionArg("Triangulated point control")
           << AOpt2007(mMinNbPts,"MinNbPts","Min number of 3D-2D correspondences to try orienting an image",{eTA2007::HDV})
           << AOpt2007(mMaxResTri,"MaxResTri","Max residual (pixel) to accept a triangulated point",{eTA2007::HDV})
           << AOpt2007(mMinAngle,"MinAngle","Min dispersion (std-dev of unit directions, ~radian) of bundles to accept a triangulated point",{eTA2007::HDV})

           << cHeaderSectionArg("Ransac & Adjustment parameters")
           << AOpt2007(mNbTriplets,"NbTriplets","Number max of triplets tested in Ransac",{eTA2007::HDV})
           << AOpt2007(mNbIterBundle,"NbIterBund","Number of refinement iterations after Ransac",{eTA2007::HDV})
           << AOpt2007(mMaxMedErr,"MaxMedErr","Max median residual (pixel) after Ransac, else the image is rejected",{eTA2007::HDV})

           << cHeaderSectionArg("Output control")
           << AOpt2007(mErrIfNotOri,"ErrIfNotOri","Error (else warning) if some images cannot be oriented",{eTA2007::HDV})
           << AOpt2007(mNameSetOri,"SetOri","Name of the output set of oriented images",{eTA2007::HDV})
           << AOpt2007(mNameSetNotOri,"SetNotOri","Name of the output set of not oriented images",{eTA2007::HDV})
           << AOpt2007(mShow,"Show","Show progress",{eTA2007::HDV})
    ;
}

std::vector<cOneHelpSampleCmp>  cAppli_OriPoseEstimComplete::Samples() const
{
    return
    {
        {
            " MMVII OriPoseEstimComplete \".*JPG\" BA24 V1 InitAll"
        }
   };
}


bool cAppli_OriPoseEstimComplete::Triangulate(cPtMulComplete & aPt) const
{
    const tConfigIm & aConf = Config(*aPt.mPair);

    // collect the bundles of the images already oriented, and their rank in the config
    std::vector<tSeg3dr>  aVSeg;
    std::vector<int>      aVRank;
    for (size_t aKIm=0 ; aKIm<aConf.size() ; aKIm++)
    {
        cSensorCamPC * aCam = mVSens.at(aConf[aKIm]);
        if (aCam)
        {
            aVSeg.push_back(aCam->Image2Bundle(KthPt(*aPt.mPair,aKIm,aPt.mKPt)));
            aVRank.push_back(aKIm);
        }
    }
    if (aVSeg.size() < 2)
       return false;  // not enough oriented images to intersect

    // check that the configuration of bundles is not degenerated : the dispersion of the
    // directions of bundles must be large enough, else the depth is too poorly determined
    std::vector<cPt3dr> aVDir;
    for (const auto & aSeg : aVSeg)
        aVDir.push_back(VUnit(aSeg.V12()));
    tREAL8 aDisp = cComputeCentroids<std::vector<cPt3dr>>::StdDev(aVDir,0.0);
    if (aDisp < mMinAngle)
       return false;

    // least-square intersection of the bundles
    cPt3dr aP3 = BundleInters(aVSeg);

    // validate : the point must be in front of all cameras and reproject close to the observation
    for (const auto aKIm : aVRank)
    {
        cSensorCamPC * aCam = mVSens.at(aConf[aKIm]);
        cPt3dr aPIm = aCam->Ground2ImageAndDepth(aP3);
        if (aPIm.z() <= 0)  // z = depth
           return false;
        if (Norm2(cPt2dr(aPIm.x(),aPIm.y()) - KthPt(*aPt.mPair,aKIm,aPt.mKPt)) > mMaxResTri)
           return false;
    }
    aPt.m3D    = aP3;
    aPt.mHas3D = true;
    return true;
}

void cAppli_OriPoseEstimComplete::UpdateHeap(cImToOrient & aIm)
{
    if (aIm.mState == cImToOrient::eState::eDone)
       return;  // already oriented, no more in the heap

    if (aIm.mState == cImToOrient::eState::eFailed)
    {
        // a failed image is given a new chance only when its number of correspondences has significantly grown
        if (aIm.mNb3D < aIm.mNbAtFail + std::max(5,aIm.mNbAtFail/5))
           return;
        aIm.mState = cImToOrient::eState::ePending;
    }
    if (aIm.mNb3D > 0)
       mHeap->UpdateOrAdd(&aIm);
}

void cAppli_OriPoseEstimComplete::Update3DPoint(const cPtMulComplete & aPt)
{
    const tConfigIm & aConf = Config(*aPt.mPair);
    for (size_t aKIm=0 ; aKIm<aConf.size() ; aKIm++)
    {
        int aNumIm = aConf[aKIm];
        if (mVSens.at(aNumIm) == nullptr)  // only images still to orient are concerned
        {
            cImToOrient & aIm = mVIms.at(aNumIm);
            aIm.mNb3D++;
            UpdateHeap(aIm);
        }
    }
}

void cAppli_OriPoseEstimComplete::AddOrientedIm(cImToOrient & aIm,cSensorCamPC * aCam)
{
    mVSens.at(aIm.mKIm) = aCam;
    aIm.mState = cImToOrient::eState::eDone;  // it has been popped from the heap, never pushed again

    // the new image may allow to triangulate points that were not yet computed
    // (only points seen by this image can change status)
    for (const auto & [aNumPt,aRank] : aIm.mObs)
    {
        cPtMulComplete & aPt = mVPts.at(aNumPt);
        if ((!aPt.mHas3D) && Triangulate(aPt))
           Update3DPoint(aPt);
    }
}

tREAL8 cAppli_OriPoseEstimComplete::RobustRefinePose(cSensorCamPC & aCam,const cSet2D3D & aSet23) const
{
    // aParamW = {quantile of residuals, sigma offset, rejection factor, exponent of weighting function}
    const std::vector<tREAL8>  aParamW {0.75,1.0,4.0,2.0};  // as in OriPoseEstimSpaceResection
    tREAL8 aRejec = 0.0;

    cCorresp32_BA aBA32(&aCam,aSet23);
    aBA32.Sys().SetFrozenFromPat(*aCam.InternalCalib(),".*",true);  // calibration frozen, only the pose is estimated

    for (int aK=0 ; aK<mNbIterBundle ; aK++)
    {
        // adaptive thresholds : sigma and rejection are computed from a quantile of current residuals
        std::vector<tREAL8> aVRes = aCam.ListAngularProjResiudal(aSet23,true);
        tREAL8 anErr = Cst_KthVal(aVRes,aParamW.at(0));
        tREAL8 aSigma = aParamW.at(1) + anErr;
        aRejec = aParamW.at(1) + anErr * aParamW.at(2);

        // weight of each correspondence : decreasing with residual, null above rejection threshold
        for (auto & aPair : aBA32.SetCorresp().Pairs())
        {
            tREAL8 aResidual = aCam.AngularProjResiudal(aPair,true);
            tREAL8 aW = 1.0 / (1.0 +std::pow(aResidual/aSigma,aParamW.at(3)));
            if (aResidual > aRejec)
               aW = 0.0;
            aPair.mWeight = aW;
        }
        aBA32.OneIteration();
    }
    return aRejec;
}


void SetDenseVect(cDenseVect<tREAL8> & aDV,int aK0,const cPt3dr &aPt)
{
   aDV.DIm().InitNull()   ;
   for (int aK=0; aK<3 ; aK++)
       aDV(aK0+aK) = aPt[aK];
   aDV(aK0+3) = 1.0;
}

void TestHomogr(const cSet2D3D & aSet32Init)
{
    cLeasSqtAA<tREAL8> aSys(8);
    cDenseVect<tREAL8> aDV(8);

    cSet2D3D aSet32= aSet32Init;
    if (1)
    {
        for ( auto & aPair : aSet32.Pairs())
            aPair.mP2 = cPt2dr(123,987) + cPt2dr(3,2) * Proj(aPair.mP3) + cPt2dr(RandUnif_0_1(),190*aPair.mP3.z());
    }


    for (const auto & aPair : aSet32.Pairs())
    {
        SetDenseVect(aDV,0,aPair.mP3);
        aSys.PublicAddObservation(1.0,aDV,aPair.mP2.x());
        SetDenseVect(aDV,4,aPair.mP3);
        aSys.PublicAddObservation(1.0,aDV,aPair.mP2.y());
    }

    cDenseVect<tREAL8> aSol = aSys.PublicSolve();
    cWeightAv<tREAL8,tREAL8> aWAvg;

    for (const auto & aPair : aSet32.Pairs())
    {
        SetDenseVect(aDV,0,aPair.mP3);
        tREAL8 aRx = aSys.ResidualOf1Eq(aDV,1.0,aSol,aPair.mP2.x());
    /*    StdOut()  <<  "   ----DV "
                   << aDV
                   << " DP=" << aSol.DotProduct(aDV) << " " <<   aPair.mP2.x()
                   << "\n"; */


        SetDenseVect(aDV,4,aPair.mP3);
        tREAL8 aRy = aSys.ResidualOf1Eq(aDV,1.0,aSol,aPair.mP2.y());
        aWAvg.Add(1.0,Square(aRx)+Square(aRy));

        //StdOut()  <<  " DV " << aRx << " "<< aRy  << aDV  << aPair.mP3 << aPair.mP2 << "\n";
    }

    //StdOut() << " Sol= " << aSol << "\n";
  //  StdOut() << " Sol= " << aSol << "\n";


    StdOut() << "Redidu Cam Homogr= " << aWAvg.Average() << "\n";

}



cSensorCamPC * cAppli_OriPoseEstimComplete::ResectionOneIm(const cImToOrient & aIm)
{
    const std::string & aNameIm = mVNames.at(aIm.mKIm);

    // build the set of 2D-3D correspondences : image observation, 3D point already triangulated
    cSet2D3D aSet23;
    for (const auto & [aNumPt,aRank] : aIm.mObs)
    {
        const cPtMulComplete & aPt = mVPts.at(aNumPt);
        if (aPt.mHas3D)
           aSet23.AddPair(KthPt(*aPt.mPair,aRank,aPt.mKPt),aPt.m3D);
    }

    cPerspCamIntrCalib * aCal = mPhProj.InternalCalibFromImage(aNameIm);
    MMVII_INTERNAL_ASSERT_User(aCal!=nullptr,eTyUEr::eUnClassedError,"No internal calibration for " + aNameIm);

    // initial pose by Ransac on minimal samples of 3 points (space resection)
    cWhichMin<tPoseR,tREAL8>  aWMin = aCal->RansacPoseEstimSpaceResection(true,aSet23,mNbTriplets);
    std::unique_ptr<cSensorCamPC> aCam(new cSensorCamPC(aNameIm,aWMin.IndexExtre(),aCal));

    // the 3 points of the Ransac minimal sample have residual 0, remove the 3 lowest for the median
    std::vector<tREAL8> aVRes = aCam->ListAngularProjResiudal(aSet23,true);
    std::sort(aVRes.begin(),aVRes.end());
    aVRes.erase(aVRes.begin(),aVRes.begin()+3);
    tREAL8 aMedErr = Cst_KthVal(aVRes,0.5);


   // TestHomogr(aSet23);
    if (aMedErr > mMaxMedErr)
    {
        bool mDebug = false;

       if (mShow)
          StdOut() << "  * " << aNameIm << " rejected, median error " << aMedErr << std::endl;

       if (mDebug)
       {
          StdOut() << "FOC= " << aCal->F() << " NB=" << aVRes.size() << "\n";
         // getchar();
       }

       return nullptr;
    }

    // optional robust refinement (skipped when NbIterBund=0)
    tREAL8 aRejec = 0.0;  // rejection threshold of the last iteration, 0 if no refinement
    if (mNbIterBundle)
       aRejec = RobustRefinePose(*aCam,aSet23);

    // count the inliers after refinement; the image is accepted only if enough of them remain
    aVRes = aCam->ListAngularProjResiudal(aSet23,true);
    int aNbIn = 0;
    for (const auto aRes : aVRes)
        if ((aRejec==0.0) || (aRes<aRejec))
           aNbIn++;
    if (aNbIn < mMinNbPts)
    {
       if (mShow)
          StdOut() << "  * " << aNameIm << " rejected, only " << aNbIn << " inliers" << std::endl;
       return nullptr;
    }
    if (mShow)
       StdOut() << "  + " << aNameIm << " oriented, " << aNbIn << "/" << aVRes.size()
                << " inliers, median error " << Cst_KthVal(aVRes,0.5) << std::endl;

    return aCam.release();
}

int cAppli_OriPoseEstimComplete::Exe()
{
    mPhProj.FinishInit();

    MMVII_INTERNAL_ASSERT_User(mMinNbPts>=6,eTyUEr::eUnClassedError,"MinNbPts must be >= 6");

    mVNames = VectMainSet(0);
    std::sort(mVNames.begin(),mVNames.end());

    // ======= [1] LOAD DATA : A = images with an orientation, B = others ==============
    // ReadCamPC with SVP::Yes : no error, null pointer, when an image has no orientation
    for (const auto & aName : mVNames)
        mVSens.push_back(mPhProj.ReadCamPC(aName,true,SVP::Yes));

    size_t aNbA = 0;
    for (const auto aCam : mVSens)
       if (aCam)
          aNbA++;
    MMVII_INTERNAL_ASSERT_User(aNbA>=2,eTyUEr::eUnClassedError,"Need at least 2 oriented images in input orientation");

    // multiple tie-points; the image names must be identical (same order) to index by image number
    std::unique_ptr<cComputeMergeMulTieP> aMTP(AllocStdFromMTP(mVNames,mPhProj,false,false,false));
    MMVII_INTERNAL_ASSERT_strong(aMTP->VNames()==mVNames,"Names are not the same in MulTieP");

    mVIms.resize(mVNames.size());
    for (size_t aK=0 ; aK<mVIms.size() ; aK++)
    {
        cImToOrient & aIm = mVIms[aK];
        aIm.mKIm       = aK;
        aIm.mNb3D      = 0;
        aIm.mHeapIndex = HEAP_NO_INDEX;
        aIm.mNbAtFail  = 0;
        aIm.mState     = mVSens[aK] ? cImToOrient::eState::eDone : cImToOrient::eState::ePending;
    }

    // memorize all the points, and for each image to orient its observations
    for (const auto & aPair : aMTP->Pts())
    {
        size_t aNbPts = NbPtsMul(aPair);
        for (size_t aKPt=0 ; aKPt<aNbPts ; aKPt++)
        {
            int aNumPt = mVPts.size();
            mVPts.push_back(cPtMulComplete{&aPair,int(aKPt),cPt3dr(0,0,0),false});
            const tConfigIm & aConf = Config(aPair);
            for (size_t aKIm=0 ; aKIm<aConf.size() ; aKIm++)
            {
                if (mVSens.at(aConf[aKIm])==nullptr)
                   mVIms.at(aConf[aKIm]).mObs.push_back({aNumPt,int(aKIm)});
            }
        }
    }

    // ======= [2] INITIAL 3D POINTS, FILL THE HEAP =====================================
    // triangulate with images of A only; the heap is ordered by number of 3D-2D correspondences
    mHeap.reset(new tHeap(cCmpImToOrient(),int(mVIms.size())));
    for (auto & aPt : mVPts)
        Triangulate(aPt);

    // count the initial 3D-2D correspondences
    for (auto & aIm : mVIms)
    {
        for (const auto & [aNumPt,aRank] : aIm.mObs)
            if (mVPts.at(aNumPt).mHas3D)
               aIm.mNb3D++;
        UpdateHeap(aIm);
    }

    // ======= [3] INCREMENTAL ORIENTATION ===============================================
    // Pop the best candidate; on failure it is marked eFailed (and may come back in the heap
    // later if enough new points appear), on success new points are triangulated, which
    // updates the heap through Update3DPoint.
    cImToOrient * aBest = nullptr;
    while (mHeap->Pop(aBest))
    {
        if (aBest->mNb3D < mMinNbPts)
           break;  // heap is ordered, all the remaining ones are worse

        cSensorCamPC * aCam = ResectionOneIm(*aBest);
        if (aCam == nullptr)
        {
            aBest->mState    = cImToOrient::eState::eFailed;
            aBest->mNbAtFail = aBest->mNb3D;
        }
        else
        {
            mVOwned.push_back(std::unique_ptr<cSensorCamPC>(aCam));
            AddOrientedIm(*aBest,aCam);
        }
    }

    // ======= [4] EXPORT ===============================================================
    // save all oriented cameras (A and new ones), and the two sets of names
    tNameSet aSetOri;
    tNameSet aSetNotOri;
    for (size_t aK=0 ; aK<mVNames.size() ; aK++)
    {
        if (mVSens[aK])
        {
           mPhProj.SaveCamPC(*mVSens[aK]);
           aSetOri.Add(mVNames[aK]);
        }
        else
           aSetNotOri.Add(mVNames[aK]);
    }
    mPhProj.CpSysCoIn2Out(true,true);  // copy the coordinate system of orientation, if it exists
    SaveInFile(aSetOri,mNameSetOri);
    SaveInFile(aSetNotOri,mNameSetNotOri);

    StdOut() << "Oriented : " << aSetOri.size() << " (initial " << aNbA << "), not oriented : " << aSetNotOri.size() << std::endl;

    // not being able to orient everything is not necessarily fatal : warning unless ErrIfNotOri
    if (aSetNotOri.size() != 0)
    {
        std::string aMes = "Some images could not be oriented, see " + mNameSetNotOri;
        if (mErrIfNotOri)
           MMVII_UserError(eTyUEr::eUnClassedError,aMes);
        MMVII_WARNING(aMes);
    }

    return EXIT_SUCCESS;
}

/* ==================================================== */
/*                                                      */
/*               MMVII                                  */
/*                                                      */
/* ==================================================== */

tMMVII_UnikPApli Alloc_OriPoseEstimComplete(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
   return tMMVII_UnikPApli(new cAppli_OriPoseEstimComplete(aVArgs,aSpec));
}

cSpecMMVII_Appli  TheSpec_OriPoseEstimComplete
(
     "OriPoseEstimComplete",
      Alloc_OriPoseEstimComplete,
      "Orient incrementally new images w.r.t. already oriented ones, from multiple tie-points",
      {eApF::Ori},
      {eApDT::TieP, eApDT::Orient},
      {eApDT::Orient},
      __FILE__
);

}; // MMVII
