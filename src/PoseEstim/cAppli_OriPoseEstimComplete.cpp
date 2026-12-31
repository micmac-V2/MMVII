#include "cMMVII_Appli.h"
#include "MMVII_PCSens.h"
#include "MMVII_Geom3D.h"
#include "MMVII_BundleAdj.h"
#include "MMVII_MeasuresIm.h"
#include "MMVII_TplHeap.h"
//#include "MMVII_DeclareAllCmd.h"

#include "MMVII_HeuristikOpt.h"

/*  Principle of the command : the images are split in A (already oriented in the input orientation)
 *  and B (to orient). Multiple tie-points seen by >=2 images of A are triangulated. Then, incrementally,
 *  the image of B having the highest number of 2D-3D correspondences is oriented by space resection
 *  (Ransac + robust refinement); once oriented, it allows to triangulate new points, which
 *  increases the counters of the remaining images, and so on until no image can be oriented.
 *  The poses of A are never modified, and the calibrations are frozen.
 */

namespace MMVII
{

class cAppli_OriPoseEstimComplete;
class cCdt2Orient;
class cParamHeapCdt2Orient;
class cCmpCdt2Orient;
typedef cCdt2Orient * tPtrCdt2Orient;
typedef cIndexedHeap<tPtrCdt2Orient,cCmpCdt2Orient,cParamHeapCdt2Orient> tHeapCdt2Orient;


/** Class for parametrization of a simulation of a "perfect" data for orthographic projection ,
    For each 2d point Pix_k we will add a random Z, that will give 3d point  Q_k that orthognally project
    on Pix(k).  Then we compute a global random simul S, and transform :

              Q_k -> S(Q_k)
*/

struct cParamSimulOrthoProj
{
    tREAL8 mAmplZ;      ///< Amplitue of random depth of each point
    tREAL8 mAmplTr;     ///< Amplitude of random tranlation of the 3D ramdom similitude
    tREAL8 mAmplSCale;  ///< Amplitude of random scale of 3D similitude


    ARG2007_STRUCT_FIELDS (
        mAmplZ,FieldSem({eTA2007::AddCom,"Amplitude of Z (~ in pixel) of ortho proj simul"}),
        mAmplTr,FieldSem({eTA2007::AddCom,"Amplitude of random Translation of ortho proj simul"}),
        mAmplSCale,FieldSem({eTA2007::AddCom,"Amplitude of random Scale of ortho proj simul"})
    )
};


struct cParamPoseEstimValide
{
    int    mNbTri = 300 ;      ///< Number of triplet teste
    int    mNbHom  = 300;      ///< Number of Hom/Triplet
    tREAL8 mProp    = 0.5;      ///< Proportion for computin
    tREAL8 mThrPix  = 15.0;


    ARG2007_STRUCT_FIELDS (
            mThrPix,FieldSem({eTA2007::HDV,{eTA2007::AddCom,"Threshold in pixel for rejection"}}),
            mProp,FieldSem({eTA2007::HDV,{eTA2007::AddCom,"Prop of residual for evaluation (0.5~median)"}}),
            mNbTri,FieldSem({eTA2007::HDV,{eTA2007::AddCom,"Number of triplet tested in ransac"}}),
            mNbHom,FieldSem({eTA2007::HDV,{eTA2007::AddCom,"Number of homologous selected for ransac"}})
    )
};


/* ---------------------------------------------------------- */
/*                                                            */
/*                     cCdt2Orient                            */
/*                                                            */
/* ---------------------------------------------------------- */




class cCdt2Orient : public cMemCheck
{
    public :
       friend class cParamHeapCdt2Orient;
       friend class cCmpCdt2Orient;
       friend class cAppli_OriPoseEstimComplete;

       cCdt2Orient(cAppli_OriPoseEstimComplete &,int aNum);


       ~cCdt2Orient();

       cSensorCamPC *   CamPC();


       void InitMatIner(const cParamSimulOrthoProj * = nullptr);
       /**  Estimation by homographic projection,  not completely achieved, results seems +-
        *   equivalent to standard estimation, even with very long focal */
       void EstimateHomogr(const cSet2D3D &);
       /// Classical estimation of central perspective
       void EstimatePC();

   private:
       cCdt2Orient(const cCdt2Orient&) = delete;
       void SimulOrthoProj(const cParamSimulOrthoProj &, cSet2D3D & aCorresp);
       void ComputePrio() ;

       void ModifInerMat(tREAL8 aWeight,const cPt2dr & aPtIm);


       cAppli_OriPoseEstimComplete & mAppli;
       int                           mNum;
       std::string                   mNameIm;
       const tIndImTiePM &           mIndexes;
       cPerspCamIntrCalib *          mCalib;
       cSensorCamPC *                mCam;
       bool                          mIsOk;
       tREAL8                        mQualityInter;
       // cSet2D3D                      mCorresp;
       cMatIner2Var<tREAL8>          mMat;
       tREAL8                        mPrio;
       int                           mIndexeHeap;


};

class cCmpCdt2Orient
{
   public :
     bool  operator () (const tPtrCdt2Orient & aCd1,const tPtrCdt2Orient & aCd2)
    {
        return aCd1->mPrio >  aCd2->mPrio;
    }
};

class cParamHeapCdt2Orient
{
   public :
    static void SetIndex( tPtrCdt2Orient & aCdt,tINT4 anIndex) { aCdt->mIndexeHeap = anIndex;}
    static int  GetIndex(const tPtrCdt2Orient &aPtrCdt)   {return aPtrCdt->mIndexeHeap; }
};

//template <class Type,class Compare, class TParam=DefaultParamHeap<Type> > class cIndexedHeap


/* ==================================================== */
/*                                                      */
/*          cAppli_OriPoseEstimComplete                 */
/*                                                      */
/* ==================================================== */

/// Command orienting incrementally a set of images B from an already oriented set A, using multiple tie-points
class cAppli_OriPoseEstimComplete : public cMMVII_Appli
{
     public :

       friend class cCdt2Orient;

        cAppli_OriPoseEstimComplete(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli &);
        int Exe() override;
        cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override;
        cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override;
        std::vector<cOneHelpSampleCmp>  Samples() const override;

     private :

        cCdt2Orient* AddOneUnOrientedImage(int aKIm);
        void TryOrientate(cCdt2Orient*);

        std::string              mSpecIm;        ///< pattern/file of all images (A and B)
        cPhotogrammetricProject  mPhProj;
        bool                     mShow;
        tREAL8                   mThsAngIter; ///< Thresold to validate an angle of intersection

        cParamPoseEstimValide     mParamPose;
        cParamSimulOrthoProj      mParamSim;
        std::vector<std::string>  mVNameIm;
        int                       mNbIm;
        cVecTiePMul               mVTPM;
        cComputeMergeMulTieP      *mCMMTP;
        std::vector<cCdt2Orient*> mVCdts;

        tHeapCdt2Orient            mHeap;

};


/* ---------------------------------------------------------- */
/*                                                            */
/*                     cCdt2Orient                            */
/*                                                            */
/* ---------------------------------------------------------- */

cCdt2Orient::cCdt2Orient(cAppli_OriPoseEstimComplete & anAppli,int aNum) :
    mAppli       (anAppli),
    mNum         (aNum),
    mNameIm      (mAppli.mVNameIm.at(mNum)),
    mIndexes      (  mAppli.mCMMTP->IndexeOf1Image(mNum)),
    mCalib        (mAppli.mPhProj.InternalCalibFromImage(mNameIm)),
    mCam          (new   cSensorCamPC(mNameIm,tPoseR::Identity(),mCalib)),
    mIsOk         (false),
    mQualityInter (1e10)
{
}

cCdt2Orient:: ~cCdt2Orient()
{
    delete mCam;
}

cSensorCamPC *   cCdt2Orient::CamPC() {return mCam;}


void cCdt2Orient::ModifInerMat(tREAL8 aWeight,const cPt2dr & aPtIm)
{
     mMat.Add(aWeight,aPtIm.x(),aPtIm.y());
}

void cCdt2Orient::InitMatIner(const cParamSimulOrthoProj * aParamSim)
{

    int aNbPts=0;
    for (const auto &[aNum,aData] : mIndexes)
    {
        const cVal1ConfTPM & aConf = Val(*aData);
        int aMult = Multiplicity(*aData);
        for (size_t aKPt=0 ; aKPt<aConf.mVHasPG.size() ; aKPt++)
        {
            if (aConf.mVHasPG.at(aKPt))
            {
                 aNbPts++;
                 cPt2dr aPtIm = KthPt(*aData,aNum,aKPt);
                 ModifInerMat(aMult-1,aPtIm);
            }
        }
    }

    ComputePrio();

     StdOut()  << " ToOrient="
              <<  " Name=" << mNameIm
              <<  " NbP="   << aNbPts
              <<  " Prio="  << mPrio
              <<  "\n";
}


void  cCdt2Orient::ComputePrio()
{
    mPrio = std::sqrt(mMat.EigenVal().second)  * mMat.S0();
}

void cCdt2Orient::SimulOrthoProj(const cParamSimulOrthoProj & aParamSim, cSet2D3D & aCorresp)
{
   cSet2D3D aNewSet;
   tSim3dR aSim =  tSim3dR::RandomSim3D(aParamSim.mAmplSCale,aParamSim.mAmplTr);
   for (const auto & aPair : aCorresp.Pairs())
   {
        cPt2dr aP2 = aPair.mP2;
        cPt3dr aP3 = TP3z(aP2,RandUnif_C()*aParamSim.mAmplZ);
        aP3 = aSim.Value(aP3);
        aNewSet.AddPair(aP2,aP3);
   }
   aCorresp = aNewSet;
}


void cCdt2Orient::EstimateHomogr(const cSet2D3D & aCorresp)
{
    cEstimOrthoGraphicProj aEOGP(aCorresp,1000);
}


void cCdt2Orient::EstimatePC()
{
    const auto & aPPose = mAppli.mParamPose;
    mAppli.mCMMTP->MakePGroundOf1Image(mNameIm,mAppli.mThsAngIter);

    cSet2D3D aCorresp;
    for (const auto &[aNum,aData] : mIndexes)
    {
        const cVal1ConfTPM & aConf = Val(*aData);
        for (size_t aKPt=0 ; aKPt<aConf.mVHasPG.size() ; aKPt++)
        {
            if (aConf.mVHasPG.at(aKPt))
            {
                 cPt2dr aPtIm = KthPt(*aData,aNum,aKPt);
                 aCorresp.AddPair(aPtIm,aConf.mVPGround.at(aKPt),1.0);
            }
        }
    }

    cWhichMin<tPoseR,tREAL8> aPM = mCalib->RansacPoseEstimSpaceResection
                                  (
                                      true,
                                      aCorresp,
                                      aPPose.mNbTri,
                                       true,
                                       aPPose.mNbHom
                                  );

    mCam->SetPose(aPM.IndexExtre());

    mAppli.mCMMTP->SetSensor(mNameIm,mCam,false,mAppli.mThsAngIter);

    for ( auto &  [aNum,aPair] :  mIndexes)
    {
        MakePGroundOf1Pair(*aPair,mAppli.mCMMTP->VSensors(),nullptr,mAppli.mThsAngIter);
    }


    std::vector<tREAL8> aVRes;
    for (const auto & aPair : aCorresp.Pairs())
        aVRes.push_back(Norm2(aPair.mP2-mCam->Ground2Image(aPair.mP3)));

    mQualityInter = NC_KthVal(aVRes,aPPose.mProp) ;
    mIsOk = mQualityInter < aPPose.mNbHom;



    StdOut()  << "IsOri="
              <<  (mIsOk ?  "+++++" : "-----")
              <<  " Name=" << mNameIm
              << " Qual=" <<   mQualityInter
              << " NbP=" << aCorresp.NbPair()
              << " Prio=" << mPrio
              << "\n";

}




/* ---------------------------------------------------------- */
/*                                                            */
/*              cAppli_OriPoseEstimComplete                   */
/*                                                            */
/* ---------------------------------------------------------- */

cAppli_OriPoseEstimComplete::cAppli_OriPoseEstimComplete
(
     const std::vector<std::string> &  aVArgs,
     const cSpecMMVII_Appli & aSpec
) :
     cMMVII_Appli   (aVArgs,aSpec),
     mPhProj        (*this),
     mShow          (true),
     mThsAngIter    (1e-4),
     mHeap          (cCmpCdt2Orient())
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

           << cHeaderSectionArg("Photogrammetry")
           << AOpt2007(mThsAngIter,"TAI","Tresholf for Angle Intersection",{eTA2007::HDV})
           << AOpt2007(mParamPose,"ParamPose","Parameters for pose estimation")

           << cHeaderSectionArg("Tuning")
           << AOpt2007(mParamSim,"Sim","Parameters for simulation",{eTA2007::HDV})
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

cCdt2Orient * cAppli_OriPoseEstimComplete::AddOneUnOrientedImage(int aKIm)
{
   cCdt2Orient * aNewCdt = new cCdt2Orient(*this,aKIm);

   aNewCdt->InitMatIner(IsInit(&mParamSim) ? &mParamSim : nullptr);
   mVCdts.push_back(aNewCdt);
   mHeap.Push(aNewCdt);

   return aNewCdt;
}


void cAppli_OriPoseEstimComplete::TryOrientate(cCdt2Orient* aPtrCdt)
{
    aPtrCdt->EstimatePC();

}



int cAppli_OriPoseEstimComplete::Exe()
{

    // ======= [0]   Different read of data
    mPhProj.FinishInit();

    mVNameIm = VectMainSet(0);
    mNbIm = mVNameIm.size();
    //  Apparenrly  still mandatory to have name order, btw no harm ...
    std::sort(mVNameIm.begin(),mVNameIm.end());

    mCMMTP = mPhProj.AllocStdFromMTP(mVNameIm,true,eTriBool::Maybe,true);
    mCMMTP->SetPGround(mThsAngIter);


    for (int aKIm=0 ; aKIm<mNbIm ; aKIm++)
    {
        if (mCMMTP->VSensors().at(aKIm)==nullptr)
        {
            AddOneUnOrientedImage(aKIm);
        }
        else
        {
            mPhProj.SaveSensor(*mCMMTP->VSensors().at(aKIm));
        }
     }


    while (! mHeap.IsEmpty())
    {
        tPtrCdt2Orient aPtrCdt = mHeap.PopVal(nullptr);
        TryOrientate(aPtrCdt);
    }


     delete mCMMTP;
     DeleteAllAndClear(mVCdts);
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
