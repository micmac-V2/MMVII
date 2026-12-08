#include "MMVII_TplHeap.h"

#include "MMVII_PoseRel.h"
#include "MMVII_Tpl_Images.h"
#include "MMVII_HeuristikOpt.h"
#include "MMVII_DeclareAllCmd.h"
#include "MMVII_Geom3D.h"
#include "MMVII_2Include_Serial_Tpl.h"

namespace MMVII
{

class cSaveNPoint
{
    public :
        cSaveNPoint(const std::vector<std::string> & aVNames);
        cSaveNPoint();

        void AddPts(const std::vector<cPt2dr> &);

        void AddData(const  cAuxAr2007 & anAux);
        const std::vector<std::string> & VNames() const;
        const std::vector<std::vector<cPt2dr>> &  VVPts() const;


    private :
        std::vector<std::string>           mVNames;
        std::vector<std::vector<cPt2dr>>   mVVPts;
};
void AddData(const  cAuxAr2007 & anAux,cSaveNPoint&);

class cSetSaveNPoint
{
    public :
       void AddCondig(const cSaveNPoint &);
       void AddData(const  cAuxAr2007 & anAux);
       const  std::vector<cSaveNPoint> & VecSaveNP()const;

     private :
        std::vector<cSaveNPoint> mVecSaveNP;
};
void AddData(const  cAuxAr2007 & anAux,cSetSaveNPoint&);


/* =================================================== */
/*                                                     */
/*                cSaveNPoint                          */
/*                                                     */
/* =================================================== */

void cSetSaveNPoint::AddCondig(const cSaveNPoint & aConf)
{
   mVecSaveNP.push_back(aConf);
}

void cSetSaveNPoint::AddData(const  cAuxAr2007 & anAux)
{
    MMVII::StdContAddData(cAuxAr2007("Pts",anAux),mVecSaveNP);

}

void AddData(const  cAuxAr2007 & anAux,cSetSaveNPoint& aSet)
{
    aSet.AddData(anAux);
}

const  std::vector<cSaveNPoint> & cSetSaveNPoint::VecSaveNP()const
{
    return mVecSaveNP;
}

/* =================================================== */
/*                                                     */
/*             cSaveNPoint1Config                      */
/*                                                     */
/* =================================================== */


cSaveNPoint::cSaveNPoint(const std::vector<std::string> & aVNames) :
    mVNames (aVNames)
{
}

cSaveNPoint::cSaveNPoint()
{
}

const std::vector<std::string> & cSaveNPoint::VNames() const {return mVNames;}
const std::vector<std::vector<cPt2dr>> &  cSaveNPoint::VVPts() const {return mVVPts;}


void cSaveNPoint::AddPts(const std::vector<cPt2dr> & aVPts)
{
    MMVII_INTERNAL_ASSERT_medium(aVPts.size()==mVNames.size(),"cSaveNPoint1Config::AddPts");
    mVVPts.push_back(aVPts);
}

void cSaveNPoint::AddData(const  cAuxAr2007 & anAux)
{
   MMVII::StdContAddData(cAuxAr2007("Names",anAux),mVNames);
   MMVII::StdContAddData(cAuxAr2007("Pts",anAux),mVVPts);

}
void AddData(const  cAuxAr2007 & anAux,cSaveNPoint& aSNP)
{
    aSNP.AddData(anAux);
}

/* =================================================== */
/*                                                     */
/*             cPairInitOfTriplet                      */
/*                                                     */
/* =================================================== */


class cPairInitOfTriplet
{
    public :
        cPairInitOfTriplet(int aK0,int aK1);
       // const std::vector<tPoseR> & Poses() const;

        int                  mK0;
        int                  mK1;
        int                  mK2;
        cCdtFinalPoseRel2Im  mCdt;
};

cPairInitOfTriplet::cPairInitOfTriplet(int aK0,int aK1) :
    mK0 (aK0),
    mK1 (aK1),
    mK2  (3-mK0-mK1)
{
}


/**  Filter a set of homologous point on residual criteria assuming the images have been oriented.
 If there is several poses, the residual is the average weight by the inverse of the median
 (we have to find a formula ...)
*/

void FilterHomOnPropResidualAng
     (
         cSetHomogCpleIm & aSetH, // Homologous point to filter
         const cPairInitOfTriplet & aPair, // vector of pose, often 1, but ther can exist multiple sol (planar case)
         const cPerspCamIntrCalib &aCam1,   // calibration of first image
         const cPerspCamIntrCalib &aCam2,   // calibraytion of second images
         tREAL8 aProp                       // proportion
     )
{
   size_t aNbPose = aPair.mCdt.mVCdt.size();
   std::vector<std::vector<tREAL8>> aVVA(aNbPose);

   // [1] Compute in VVA, for each pose, the vector of residual
   {
       // 1.1 make the pose interfaced for AnglesInterBundles (add Identity for first image)
      std::vector<std::vector<tPoseR>> aVVPoses;
      for (const auto & aCdt : aPair.mCdt.mVCdt)
      {
         std::vector<tPoseR> aVP{tPoseR::Identity(),aCdt.mPose};
         aVVPoses.push_back(aVP);
      }

      // 1.2 Compute the residual
      for (size_t aKH=0 ; aKH<aSetH.NbH() ; aKH++)
      {
          const cHomogCpleIm & aCple = aSetH.KthHom(aKH);
          cPt3dr aDir1 = aCam1.DirBundle(aCple.mP1);
          cPt3dr aDir2 = aCam1.DirBundle(aCple.mP2);
          std::vector aVDir{aDir1,aDir2};

          for (size_t aKP = 0 ; aKP<aNbPose ; aKP++ )
          {
             auto [anAng,aPG] = AnglesInterBundles(aVVPoses.at(aKP),aVDir.data(),1e-6);
             aVVA.at(aKP).push_back(anAng);
          }
      }
   }

   // [2] Compute in VA, for each cple, a weighted average of residual
   std::vector<tREAL8> aVAngles;
   {
      // 2.1  Compute the median for each pose in aVMedA
      std::vector<tREAL8> aVMedA;
      tREAL8 aSumMedA = 0.0;
      for (const auto & aVA : aVVA)
      {
          tREAL8 aMedA = ConstMediane  (aVA);
          aVMedA.push_back(aMedA);
          aSumMedA += aMedA;
      }

      // 2.2  Compute the weight Average, the formula is expected to
      //   - if the poses are ~ equivalent, they are probably all +-  good residual, and it will
      //     supress outlayr
      //   - else if on pose is much better, it will dominate the other
      for (size_t aKH=0 ; aKH<aSetH.NbH() ; aKH++)
      {
          cWeightAv<tREAL8> aAvgA;
          for (size_t aKA=0 ; aKA<aNbPose ; aKA++)
              aAvgA.Add(aSumMedA/aVMedA.at(aKA),aVVA.at(aKA).at(aKH));
           aVAngles.push_back(aAvgA.Average());
      }
   }

   // [3] Finally filter homologous over threshold
   tREAL8 aThresh =  Cst_KthVal(aVAngles,aProp);
   cSetHomogCpleIm aNewSetH;
   for (size_t aKH=0 ; aKH<aSetH.NbH() ; aKH++)
   {
       if (aVAngles.at(aKH)<= aThresh)
          aNewSetH.Add(aSetH.KthHom(aKH));
   }
   // StdOut()  << "SIZZZ " << aSetH.SetH().size() << " => " << aNewSetH.SetH().size() << "\n";
   aSetH = aNewSetH;
}


/* ******************************************** */
/*                                              */
/*            cOneSolOriTriplet                 */
/*                                              */
/* ******************************************** */



cDataSolOriTriplet::cDataSolOriTriplet() :
    mP0      (tPoseR::Identity()),
    mScore   (1e8)
{
}

class cOneSolOriTriplet : public cMemCheck,
                          public cDataSolOriTriplet
{
      public :
         cOneSolOriTriplet(const std::string& aMsg, const std::vector<tPoseR> & aVPose);
         void SetPoses(tREAL8 aFocM,const std::vector<std::string>& aVN);

         cElemBA  mEBA;
         std::string mMsg;


       //  tREAL8   mScore;  ///<  Score, Rank-Weighted
       //  std::optional<cPt2dr> mDistGT; ///< Distance to ground truth

      private :
         cOneSolOriTriplet(const cOneSolOriTriplet & ) = delete;

};

cOneSolOriTriplet::cOneSolOriTriplet(const std::string& aMsg,const std::vector<tPoseR> & aVPose) :
    mEBA     (eModResBund::eAngle,aVPose),
    mMsg     (aMsg)
  //,
   // mScore   (1e8),
   // mDistGT  (cPt2dr(-1.0,-1.0))
{
}

void cOneSolOriTriplet::SetPoses(tREAL8 aFocM,const std::vector<std::string>& aVN)
{
    mVNames = aVN;
    mP01 = mEBA.CurPose().at(1);
    mP02 = mEBA.CurPose().at(2);
    mScore *= aFocM;

    if (mDistGT.has_value())
    {
        mDistGT = mDistGT.value()*aFocM;
    }
}

void AddData(const  cAuxAr2007 & anAux,cDataSolOriTriplet & aDSOT)
{
   MMVII::StdContAddData(cAuxAr2007("Names",anAux),aDSOT.mVNames);
   MMVII::AddData(cAuxAr2007("Pose01",anAux),aDSOT.mP01);
   MMVII::AddData(cAuxAr2007("Pose02",anAux),aDSOT.mP02);
   MMVII::AddData(cAuxAr2007("ScorePix",anAux),aDSOT.mScore);
//   MMVII::AddOptData(anAux,"NbPts3",aDSOT.mNbPts3);
   MMVII::AddOptData(anAux,"GTDisTrRot",aDSOT.mDistGT);
   MMVII::AddOptData(anAux,"NbPts3",aDSOT.mNbPts3);
}


/* ******************************************** */
/*                                              */
/*            cOriTriplets                      */
/*                                              */
/* ******************************************** */


/*
const std::vector<tPoseR> & cPairInitOfTriplet::Poses() const
{
    return mCdt.mVCdt
}
*/


class cOriTriplets : public cMemCheck
{
   public :
            cOriTriplets
            (
                 std::vector<std::string>,
                 const cPhotogrammetricProject &,
                 const cPt2dr& aRanTrR,
                 const std::vector<tPoseR> & aVPoseRef,
                 bool Show,
                 cTimerSegm  *,
                 int aNbIterInit,
                 const cPt2di&  aForceKP,
                int aOriInitUnused = -1
            );

            void Refine(int aNbFull);

            ~cOriTriplets();
            typedef std::vector<tPoseR>* tPtrVPoses;

            const cOneSolOriTriplet * BestSol() const;
            const tREAL8 BestScore() const {return mBestScore;}

            const cComputeMergeMulTieP * TiepMFull() const;
            const cComputeMergeMulTieP * TiepMAvg() const;

            const cPerspCamIntrCalib* Calib(int) const;
             cPerspCamIntrCalib* Calib(int) ;



   private :

            cOriTriplets(const cOriTriplets &) = delete;

            int GetOriUnused(int aDef);

            /// Compute Dir bundles in PGrounds, retunr triple point bundles
            const std::vector<cPt3dr> * ComputeDirBundles(cComputeMergeMulTieP * );
            void TestSol(const std::string & aMsg,const tPoseR& aPose0,const tPoseR&aPose1,const tPoseR& aPose2);

            cPairInitOfTriplet *  ReadPoseRel(int aK1,int aK2);

            void ComputeLambdaFrom3P(const std::vector<tPoseR> &,const cPt3dr*);

            void OneIterSol(cComputeMergeMulTieP&,cOneSolOriTriplet &);

            const cPhotogrammetricProject&      mPhProj;

            std::vector<std::string>            mVNames;
            std::map<cPt2di,cPairInitOfTriplet *>   mMapPoses;

            cPairInitOfTriplet *                mVPoses01;
            cPairInitOfTriplet *                mVPoses02;
            cPairInitOfTriplet *                mVPoses12;
            std::vector<cPairInitOfTriplet *>   mVVPoses;


            int                                mOriInitUnused ;
            std::vector<cPt2di>                mVecK;
            int                                mKA;
            int                                mKB;
          //  int                                mKC;

            std::vector<cPerspCamIntrCalib*>   mVCalibs;

            cComputeMergeMulTieP *             mTiepMFull;
            cComputeMergeMulTieP *             mTiepMAvg;
            cComputeMergeMulTieP *             mTiepMSmall;



            const cPairInitOfTriplet *                   mVPA;
            const cPairInitOfTriplet *                   mVPB;


            std::vector<tREAL8>                mVLambda2;
            tREAL8                             mFocMoy;
            tREAL8                             mBestScore;
            cOneSolOriTriplet *                mBestSol;
            std::vector<cOneSolOriTriplet*>    mVSols;
            cPt2dr                             mRandTrR;
            const std::vector<cPt3dr> *        mVP3;
            std::vector<tPoseR>                mVPosesRef;
            bool                               mWithPoseRef;
            bool                               mShow;
            cTimerSegm*                        mTimeSegm;
};



cOriTriplets::cOriTriplets
(
        std::vector<std::string> aVN,
        const cPhotogrammetricProject & aPhProj,
        const cPt2dr & aRanTrR,
        const std::vector<tPoseR> & aVPoseRef,
        bool                        Show,
        cTimerSegm  *               aTimeS,
        int                         aNbIterInit,
        const cPt2di    &           aForceKP,
        int                         aDefOriInitUnused

) :
   // mVNames    (aVNames),
    mPhProj    (aPhProj),
    mVNames     (aVN),
    mVPoses01  (ReadPoseRel(0,1)),
    mVPoses02  (ReadPoseRel(0,2)),
    mVPoses12  (ReadPoseRel(1,2)),
    mVVPoses   ({mVPoses01,mVPoses02,mVPoses12}),

    mOriInitUnused (GetOriUnused(aDefOriInitUnused)),
    mVecK          ({{1,2},{0,2},{0,1}}),
    mKA            (mVecK.at(mOriInitUnused).x()),
    mKB            (mVecK.at(mOriInitUnused).y()),

    mVPA       (mVVPoses.at(mKA)),
    mVPB       (mVVPoses.at(mKB)),


    mFocMoy    (0.0),
    mBestScore (1e10),
    mBestSol   (nullptr),
    mRandTrR   (aRanTrR),
    mVP3       (nullptr),
    mVPosesRef (aVPoseRef),
    mWithPoseRef (mVPosesRef.size()==3),
    mShow        (Show),
    mTimeSegm    (aTimeS)
{

    //  ---------------- Read internal calibs & compute avg foc ------------------
    for (const auto & aName :  mVNames)
    {
        mVCalibs.push_back(mPhProj.InternalCalibFromImage(aName));
        mFocMoy += mVCalibs.back()->F();
    }
    mFocMoy /= mVCalibs.size();

    cAutoTimerSegm aTSFH(mTimeSegm,"FilterHom");
    // ----- read homologous points by pair, and filter them of pose residual -------------
    cMemoryInterfImportHom aMIIH;
    for (size_t aK1=0 ; aK1< mVNames.size() ; aK1++)
    {
        const std::string & aN1 = mVNames.at(aK1);
        for (size_t aK2=aK1+1 ; aK2<mVNames.size() ; aK2++)
        {
            const std::string & aN2 = mVNames.at(aK2);
            cSetHomogCpleIm aSetH;

            int aNbInit;
            mPhProj.ReadHomolMultiSrce(aNbInit,aSetH,aN1,aN2);
            MMVII_INTERNAL_ASSERT_always(aNbInit!=0,"No source for homologous point");

            FilterHomOnPropResidualAng(aSetH,*mMapPoses[cPt2di(aK1,aK2)], *mVCalibs.at(aK1),*mVCalibs.at(aK2),0.85);

            MMVII_INTERNAL_ASSERT_always(aNbInit,"No Data for homol in cOriTriplets\n");
            aMIIH.Add(aSetH,aN1,aN2);
        }
    }

    cAutoTimerSegm aTS_RH(mTimeSegm,"ReduceHom");

    mTiepMFull = new cComputeMergeMulTieP(mVNames,&aMIIH); // full tie point
    mTiepMAvg    = new cComputeMergeMulTieP(*mTiepMFull,2000); // filter 2000 on random
    mTiepMSmall    = new cComputeMergeMulTieP(500,*mTiepMAvg);  // filter 500 on spatial homogeneity


    cAutoTimerSegm aTS_DB(mTimeSegm,"DirBund");

    mVP3 = ComputeDirBundles(mTiepMAvg);
    ComputeDirBundles(mTiepMSmall);
    ComputeDirBundles(mTiepMFull);

    // StdOut() << "VP3===" << mVP3 << "\n";
    if ((mVP3==nullptr) || (mVP3->size()/3 < 5))
    {
        return;
    }

    MMVII_INTERNAL_ASSERT_always((mVP3->size()%3)==0,"Bad size for aVP3 in cOriTriplets ");

    cAutoTimerSegm aTS_IS(mTimeSegm,"InitSol");


    for (size_t aKSolA=0 ; aKSolA<mVPA->mCdt.mVCdt.size() ; aKSolA++)
    {
        for (size_t aKSolB=0 ; aKSolB<mVPB->mCdt.mVCdt.size() ; aKSolB++)
        {
             if (   (!IsInit(&aForceKP)) || (aForceKP == cPt2di(aKSolA,aKSolB)) )
             {
                const tPoseR & aPoseA = mVPA->mCdt.mVCdt.at(aKSolA).mPose;
                const tPoseR & aPoseB = mVPB->mCdt.mVCdt.at(aKSolB).mPose;
                std::string aMsg = "KP_AB:" + ToStr(aKSolA) +  ToStr(aKSolB);

                if (mOriInitUnused==0)
                {
                    TestSol(aMsg,aPoseA.MapInverse(),aPoseB.MapInverse(),tPoseR::Identity());
                }
                else if (mOriInitUnused==1)
                    TestSol(aMsg,aPoseA.MapInverse(),tPoseR::Identity(),aPoseB);  // 01 12
                else if (mOriInitUnused==2)
                    TestSol(aMsg,tPoseR::Identity(),aPoseA,aPoseB);  // 01 02
             }
        }

    }


    MMVII_INTERNAL_ASSERT_always(!mVSols.empty(),"No Sol in cOriTriplets");

    cAutoTimerSegm aTS_BA(mTimeSegm,"BundleAdj");

    if (mShow)
       StdOut() << Color::title <<  "\n---------  Begin Iter all sol, TieP Small ---------------------------\n" << Color::end;
    for (int aNbIter=0 ; aNbIter<aNbIterInit ; aNbIter++)
    {
        if (mShow)
           StdOut() << Color::sub_title <<  "---------   One Iter ---------------------------\n" << Color::end;
        cWhichMin<cOneSolOriTriplet*,tREAL8> aWMin;
        for (auto & aPtrSol : mVSols)
        {
            OneIterSol(*mTiepMSmall,*aPtrSol);
            aWMin.Add(aPtrSol,aPtrSol->mScore);
        }
        mBestSol = aWMin.IndexExtre();
       // dont update, if to low : can create pronlem
       // mBestScore = mBestSol->mScore;

    }

    /*
    if (mShow)
       StdOut() <<  Color::descr <<  "\n--------- Begin best sol, TieP Smalle---------------------------\n" << Color::end;
    for (int aNbIter=0 ; aNbIter<2 ; aNbIter++)
    {
        OneIterSol(*mTiepMSmall,*mBestSol);
    }

    if (mShow)
       StdOut() <<  Color::descr << "\n--------- Begin best sol, TieP Avg---------------------------\n" <<  Color::end;
    for (int aNbIter=0 ; aNbIter<2 ; aNbIter++)
    {
        OneIterSol(*mTiepMAvg,*mBestSol);
    }

    if (mShow)
       StdOut()  <<  Color::descr  << "\n--------- Begin best sol, TieP Full ---------------------------\n"  <<  Color::end; ;
    OneIterSol(*mTiepMFull,*mBestSol);

    mBestSol->SetPoses(mFocMoy,mVNames);
    */
}


void cOriTriplets::Refine(int aNbFull)
{
    cAutoTimerSegm aTS_BA(mTimeSegm,"RefineBA");

    if (mShow)
       StdOut() << Color::title <<  "\n\n---------  Begin  Refine --------------------------\n" << Color::end;

    if (mShow)
       StdOut() <<  Color::sub_title <<  "\n---------TieP Small--------------------------\n" << Color::end;
    for (int aNbIter=0 ; aNbIter<2 ; aNbIter++)
    {
        OneIterSol(*mTiepMSmall,*mBestSol);
    }

    if (mShow)
       StdOut() <<  Color::sub_title << "\n--------- TieP Avg---------------------------\n" <<  Color::end;
    for (int aNbIter=0 ; aNbIter<2 ; aNbIter++)
    {
        OneIterSol(*mTiepMAvg,*mBestSol);
    }

    if (mShow)
       StdOut()  <<  Color::sub_title  << "\n---------  TieP Full ---------------------------\n"  <<  Color::end; ;

    for (int aNbIter=0 ; aNbIter<aNbFull ; aNbIter++)
    {
        OneIterSol(*mTiepMFull,*mBestSol);
    }

    mBestSol->SetPoses(mFocMoy,mVNames);
}

cOriTriplets::~cOriTriplets()
{
    delete mTiepMFull;
    delete mTiepMAvg;
    delete mTiepMSmall;

    DeleteAllAndClear(mVSols);

    for (auto [aP,aVect] : mMapPoses)
        delete aVect;
}

int cOriTriplets::GetOriUnused(int aDef)
{
    if (aDef>=0)
        return aDef;

    cWhichMax<int,tREAL8> aWMax;
    for (size_t aK3 = 0 ; aK3<mVVPoses.size() ; aK3++)
        aWMax.Add(aK3,mVVPoses.at(aK3)->mCdt.mNbPts);

    return aWMax.IndexExtre();
}



const cOneSolOriTriplet * cOriTriplets::BestSol() const
{
    return mBestSol;
}

const cComputeMergeMulTieP * cOriTriplets::TiepMFull() const
{
    return mTiepMFull;
}

const cComputeMergeMulTieP * cOriTriplets::TiepMAvg() const
{
    return mTiepMAvg;
}

const cPerspCamIntrCalib* cOriTriplets::Calib(int aK) const
{
    return mVCalibs[aK];
}


 cPerspCamIntrCalib* cOriTriplets::Calib(int aK)
{
    return mVCalibs[aK];
}

const std::vector<cPt3dr> * cOriTriplets::ComputeDirBundles(cComputeMergeMulTieP * aMTP )
{
    const std::vector<cPt3dr> * aVP3 = nullptr;
    for ( auto & [aConf,aPts] : aMTP->Pts())
    {
        size_t aNbPts = aPts.mVPIm.size();
        aPts.mVPGround.reserve(aNbPts);
        int aNbIm = aConf.size();
        MMVII_INTERNAL_ASSERT_always((aNbPts%aNbIm)==0,"Bad size in cComputeMergeMulTieP");

        for (size_t aKPts =0 ; aKPts <aNbPts ; aKPts++)
        {
            int aKIm = aKPts%aNbIm;
            aPts.mVPGround.push_back(mVCalibs.at(aKIm)->DirBundle(aPts.mVPIm.at(aKPts)));
        }
        if (aConf.size()==3)
            aVP3 = & aPts.mVPGround;
    }
    return aVP3;
}



 cPairInitOfTriplet *  cOriTriplets::ReadPoseRel(int aK1,int aK2)
{
    std::string aNI1 = mVNames.at(aK1);
    std::string aNI2 = mVNames.at(aK2);
    MMVII_INTERNAL_ASSERT_always(aNI1<aNI2,"ReadPoseRel non ordered");


    std::string aName =  mPhProj.OriRel_NameOriPair2Images(aNI1,aNI2,true);

    cPairInitOfTriplet * aResult = new cPairInitOfTriplet(aK1,aK2);
    ReadFromFile(aResult->mCdt,aName);
    //std::vector<tPoseR>*
  /*  tPtrVPoses aResult = new std::vector<tPoseR> ;

    for (const auto & aCdt : aSetCdt.mVCdt)
    {
        aResult->push_back( aCdt.mPose);
    }*/

    mMapPoses[cPt2di(aK1,aK2)] = aResult;

    return aResult;
}


void cOriTriplets::ComputeLambdaFrom3P
    (
            const std::vector<tPoseR> & aVPose,
            const cPt3dr* aDataPt
    )
{
     int aK0 = mVPA->mK0;
     int aK1 = mVPA->mK1;

     tSeg3dr aBund0(aVPose.at(aK0).Tr(),aVPose.at(aK0).Value(aDataPt[aK0]));
     tSeg3dr aBund1(aVPose.at(aK1).Tr(),aVPose.at(aK1).Value(aDataPt[aK1]));
     cPt3dr aPGround = BundleInters(aBund0,aBund1);

     // X TR2 + Y R2(P2) = PGround
     int aK2 = mVPA->mK2;
     tSeg3dr aBund2(cPt3dr(0,0,0),aVPose.at(aK2).Tr());
     tSeg3dr aBund3(aPGround,aPGround+aVPose.at(aK2).Rot().Value(aDataPt[aK2]));

     cPt3dr aCoeff;
     BundleInters(aCoeff,aBund2,aBund3);
     mVLambda2.push_back(aCoeff.x());
}

void cOriTriplets::TestSol
     (
            const std::string & aMsg,
            const tPoseR& aPose0,
            const tPoseR&aPose1,
            const tPoseR& aPose2
     )
{
    std::vector<tPoseR> aVPose{aPose0,aPose1,aPose2};
    // Eventually randomize
    if (IsNotNull(mRandTrR))
    {
        for (auto & aPose : aVPose)
            aPose = aPose * tPoseR(cPt3dr::PRandC()*mRandTrR.x(),tRotR::RandomRot(mRandTrR.y()));
    }

   // NormalizePosesRef(aVPose);


    // compute all the possible lambdas
    for (size_t aKPt=0 ; aKPt<mVP3->size() ; aKPt+=3 )
    {
         ComputeLambdaFrom3P(aVPose,mVP3->data()+aKPt);
    }

    // estimate lambda and set the value of Pose(2)
    tREAL8 aL2 = NonConstMediane(mVLambda2);

    aVPose.at(mVPA->mK2) = tPoseR(aVPose.at(mVPA->mK2).Tr()*aL2,aVPose.at(mVPA->mK2).Rot());

    NormalizePosesRef(aVPose);



    // Add a new solution
    mVSols.push_back(new cOneSolOriTriplet(aMsg,aVPose));
    cOneSolOriTriplet & aSol = * mVSols.back();
    cElemBA & anEBA = aSol.mEBA;

    int aNbNeg=0;
    // ---- compute the vector of residual ------------------------------
    std::vector<tREAL8> aVRes;
    for ( auto & [aConf,aPts] : mTiepMSmall->Pts())
    {
        size_t aNbPts = aPts.mVPIm.size();
        int aNbIm = aConf.size();
        MMVII_INTERNAL_ASSERT_always((aNbPts%aNbIm)==0,"Bad size in cComputeMergeMulTieP");

        for (size_t aKPts =0 ; aKPts <aNbPts ; aKPts+=aNbIm)
        {
            const cPt3dr* aPtrPts = aPts.mVPGround.data()+aKPts;
            auto [aRes,aPGr] = anEBA.InterBundles(aConf,aPtrPts,1e-6);
            if (aRes>=0)
            {
               aVRes.push_back(aRes);
            }
            else
            {
                aNbNeg++;
            }
        }
    }
   // StdOut() << "NBNEG=" << aNbNeg << "\n";

    // memorize the residual of thi sol, and update best residus
    aSol.mScore =  RankWeigthedAverage(aVRes,1.0,false);
    aSol.mNbPts3  = int(aVRes.size());
    UpdateMin(mBestScore,aSol.mScore );
}



void cOriTriplets::OneIterSol(cComputeMergeMulTieP& aMTP,cOneSolOriTriplet & aSol)
{
  cElemBA & anEBA = aSol.mEBA;
  cWeightAv<tREAL8> aResWAvg;

  int aNb3 = 0;
  int aNb2 = 0;

  for ( auto & [aConf,aPts] : aMTP.Pts())
  {
      size_t aNbPts = aPts.mVPIm.size();
      int aNbIm = aConf.size();

      if (aNbIm==2) aNb2+=aNbPts;
      else if (aNbIm==3) aNb3+=aNbPts;
      else
      {
          MMVII_INTERNAL_ERROR("Bad numer of points : " + ToStr(aNbPts));
      }

      // tREAL8 aWNb = 1.0; // std::pow(aNbIm,4.0);


      for (size_t aKPts =0 ; aKPts <aNbPts ; aKPts+=aNbIm)
      {
          const cPt3dr* aPtrPts = aPts.mVPGround.data()+aKPts;
          auto [aRes1,aPGr] = anEBA.InterBundles(aConf,aPtrPts,1e-6);
         // tREAL8 aW =   aWNb / (1.0 + Square(aRes1/(4.0*mBestScore)));

         // We separate the weight of average and the weight of adjustment,
         //  for adjsutement we are rather strict with outlayer, for average
         // we make a softer penalization, because else, in some complicated case
         // with few outlayer it select the bad solution

          tREAL8 aWAvg =  std::pow(aNbIm,4.0) / (1.0 + std::sqrt(aRes1/(4.0*mBestScore)));
          tREAL8 aWBA =   aNbIm / (1.0 + Square(aRes1/(4.0*mBestScore)));


          tREAL8 aRes2 = anEBA.AddHom_NCam(aConf,aPtrPts,aPGr,aWBA);

          aResWAvg.Add(aWAvg,aRes2);
      }
  }



  anEBA.OneIter(1e-5);
  aSol.mScore = aResWAvg.Average();

  if (mShow)
  {
      StdOut() << "   * "
              << "OneIterSol  "  << aSol.mMsg
              << " Best:"  << mBestScore * mFocMoy
              << " Avg:"  << aResWAvg.Average() * mFocMoy
              << " %3/T=" <<  (aNb3*100.0) /(aNb3+aNb2)
     ;
  }
  if (mWithPoseRef)
  {
          std::vector<tPoseR> aVP = anEBA.CurPose();
          aSol.mDistGT = cPt2dr(0,0);
          cPt2dr & aDGT = aSol.mDistGT.value();
          for (size_t aKP=0 ; aKP<mVPosesRef.size() ; aKP++)
          {
              aDGT.x() += Norm2( aVP.at(aKP).Tr()-mVPosesRef.at(aKP).Tr());
              aDGT.y() += aVP.at(aKP).Rot().Dist(mVPosesRef.at(aKP).Rot());
          }
          aDGT =  (aDGT / 2.0);
          if (mShow)
             StdOut()  << " DRef=" << aDGT  * mFocMoy ;
  }
  if (mShow)
      StdOut() << "\n";
}



   /* ********************************************************** */
   /*                                                            */
   /*                 cAppli_OriRel2Im                           */
   /*                                                            */
   /* ********************************************************** */

class cAppli_OriRelTripletsOfIm : public cMMVII_Appli
{
     public :

        static const int RESULT_NO_POSE = 2007;

        typedef cIsometry3D<tREAL8>  tPose;

        cAppli_OriRelTripletsOfIm(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec,int aMode);
        int Exe() override;
        cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override ;
        cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override ;
       //  std::vector<std::string>  Samples() const override;

     private :
        cOriTriplets * Do1Triplet(const std::vector<std::string> & a3Names);

        void DoTripletOf1Image();
        void DoAllTriplet();

        void GenerateVirtualTieP(const cOriTriplets*,cSaveNPoint&);


        int                       mModeCompute;
        cPhotogrammetricProject   mPhProj;
        std::string               mIm1;
        std::string               mIm2;
        std::string               mIm3;
        cPt2dr                    mRanTrR;
        bool                      mUseOri4GT;
        std::string               mFolderOriGT;
        bool                      mShow;
        cTimerSegm  *             mTimeSegm ;
        bool                      mGenVirtTP;  ///< Generate Virtual Tie poin (if MulTiePoint Out)
        eDistrVirTPs              mDistribVirTPs;
        int                       mNbIterInit;
        cPt2di                    mForceKP;
        int                       mOriInitUnused;
        int                       mNbFull;
};

cAppli_OriRelTripletsOfIm::cAppli_OriRelTripletsOfIm
(
      const std::vector<std::string> & aVArgs,
      const cSpecMMVII_Appli & aSpec,
      int aMode
) :
    cMMVII_Appli  (aVArgs,aSpec),
    mModeCompute  (aMode),
    mPhProj       (*this),
    mRanTrR       (0,0),
    mUseOri4GT    (false),
    mShow         (mModeCompute==0),
    mGenVirtTP    (false),
    mDistribVirTPs(eDistrVirTPs::e5Pts),
    mNbIterInit   (4),
    mForceKP      (-1,-1),
    mOriInitUnused (-1),
    mNbFull         (2)
{
}


cCollecSpecArg2007 & cAppli_OriRelTripletsOfIm::ArgObl(cCollecSpecArg2007 & anArgObl)
{
     if (mModeCompute==0)
     {
         anArgObl
              << Arg2007(mIm1,"name first image",{eTA2007::FileImage})
              << Arg2007(mIm2,"name second image",{eTA2007::FileImage})
              << Arg2007(mIm3,"name second image",{eTA2007::FileImage})
         ;
     }
     if (mModeCompute==1)
     {
         anArgObl << Arg2007(mIm1,"name first image",{eTA2007::FileImage})

          ;
     }
     if (mModeCompute==2)
     {
        // anArgObl     ;
     }

     anArgObl  <<  mPhProj.DPOriRel().ArgDirInMand()
               <<  mPhProj.DPOrient().ArgDirInMand("Input orientation for calibration")  ;


     if (mModeCompute==0)
     {
         anArgObl  <<  mPhProj.DPOrient().ArgDirOutMand("Output orientation for save result")  ;
     }

     return anArgObl;
}

cCollecSpecArg2007 & cAppli_OriRelTripletsOfIm::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
   return       anArgOpt
           << cHeaderSectionArg("Input for tie points (at least one must  be provided)")
            <<  mPhProj.DPTieP().ArgDirInOpt()
            <<  mPhProj.DPGndPt2D().ArgDirInOpt()
            <<  mPhProj.DPMulTieP().ArgDirInOpt()

           << cHeaderSectionArg("Export virtual points")
           << mPhProj.DPMulTieP().ArgDirOutOpt(NP_VirTP,"Output folder for virtual tie points")
           << AOpt2007(mDistribVirTPs,NP_DistribVirTP,"Distribution of virtual tie points",{eTA2007::HDV})

            << cHeaderSectionArg("Testing")
            <<  AOpt2007(mRanTrR,"RanTrR","Random for Trans&Rot (test & tune)",{eTA2007::HDV})
            <<  AOpt2007(mShow,"Show","Show details of result",{eTA2007::HDV})
            <<  AOpt2007(mUseOri4GT,"UseOriGT","Set if orientation contains also exterior as a ground truth",{eTA2007::HDV})
            <<  AOpt2007(mFolderOriGT,"OriGT","If ground truth ori != calib")
            <<  AOpt2007(mNbIterInit,"NbIt0","Number of iteration with multipl sole",{eTA2007::Tuning})
            <<  AOpt2007(mForceKP,"ForceKP","Force KthSol init of 2 pairs",{eTA2007::Tuning})
            <<  AOpt2007(mOriInitUnused,"OriInitUnused","Force which oriente is used",{eTA2007::Tuning})
            <<  AOpt2007(mNbFull,"NbIF","Number of iter full resol",{eTA2007::HDV})
    ;
}

cOriTriplets * cAppli_OriRelTripletsOfIm::Do1Triplet(const std::vector<std::string> & a3Names)
{
   // static int aCpt = 0; aCpt++;
   // StdOut() << " Do1TripletDo1Triplet=" << a3Names  << " Cpt=" << aCpt<< "\n";

    std::vector<tPoseR>      aVPoseRef;
    mUseOri4GT = mUseOri4GT ||  IsInit(&mFolderOriGT);

    if (mUseOri4GT)
    {
        std::string aOriGT = ValWithDef(mFolderOriGT,mPhProj.DPOrient().DirIn());
        for (const auto & aNameIm : a3Names)
        {
            aVPoseRef.push_back(mPhProj.ReadCamPCFromFolder(aOriGT,aNameIm,true)->Pose());
        }

        NormalizePosesRef(aVPoseRef);
    }

    cOriTriplets * anOri3 = new cOriTriplets(a3Names,mPhProj,mRanTrR,aVPoseRef,mShow,mTimeSegm,mNbIterInit,mForceKP,mOriInitUnused);
    anOri3->Refine(mNbFull);

    if (mPhProj.DPOrient().DirOutIsInit())
    {
        const cOneSolOriTriplet* aBSol = anOri3->BestSol();

      //  if (mShow) StdOut() << "OUT=" << mPhProj.DPOrient().DirOut() << "\n";

        cSensorCamPC aCam1(a3Names.at(0),aBSol->mP0,anOri3->Calib(0));
        mPhProj.SaveCamPC(aCam1);

        cSensorCamPC aCam2(a3Names.at(1),aBSol->mP01,anOri3->Calib(1));
        mPhProj.SaveCamPC(aCam2);

        cSensorCamPC aCam3(a3Names.at(2),aBSol->mP02,anOri3->Calib(2));
        mPhProj.SaveCamPC(aCam3);
    }

    return anOri3;
}

void cAppli_OriRelTripletsOfIm::DoAllTriplet()
{
    tNameSet aSetN1;
    ReadFromFile(aSetN1,mPhProj.OriRel_NameAllImages(true));
    std::vector<std::string > aVecStr = ToVect(aSetN1);

    // =========== Parse these images to generate a list of command ============
    std::list<cParamCallSys> aListCom;

    for (size_t aKName=0 ; aKName<aVecStr.size() ; aKName++ )
    {
        const std::string & aName  = aVecStr.at(aKName);
        cParamCallSys aParam(cMMVII_Appli::FullBin(),TheSpec_OriRelTripletsOf1m.Name(),aName);

        for (size_t aKP=2 ; aKP<mArgv.size() ; aKP++)
        {
             aParam.AddArgs(mArgv[aKP]);
        }
        aParam.AddArgs(GIP_LevCall + "=" + ToStr(mLevelCall+1));
        aParam.AddArgs(GIP_KthCall + "=" +  ToStr(aKName));


        aListCom.push_back(aParam);
        //StdOut() << aParam.Com() << "\n";
    }

 //   StdOut() << "LLLEVVL=" << mLevelCall << "\n"; getchar();

    ExeComParal(aListCom,OutIsNone());
    //  Merge the virtual point in a multiple tie poinst
    if (mGenVirtTP)
    {
        int aCpt = 0;  // counter for index of tie point
        //  Map  image ->  Multiple Tie Points
        std::map<std::string,cVecTiePMul> aMap;
        for (const auto& aName : aVecStr) // parse all images
        {
            // read a dmp files
            cSetSaveNPoint aSaveNP;
            ReadFromFile(aSaveNP,mPhProj.OriRel_NameVirtualTieP(aName,true));
            for (const auto & aSaveNP : aSaveNP.VecSaveNP())
            {
                // extract the adresse of cVecTiePMul for as set of name
                std::vector<cVecTiePMul*> aVTPM;
                for (const auto & aName : aSaveNP.VNames())
                {
                    aVTPM.push_back(&aMap[aName]);
                    aVTPM.back()->mNameIm = aName;
                }

                //  now put the points
                for (const auto & aVPt : aSaveNP.VVPts())
                {
                    for (size_t aKPt=0 ; aKPt<aVPt.size() ; aKPt++)
                    {
                        aVTPM.at(aKPt)->mVecTPM.push_back(cTiePMul(aVPt[aKPt],aCpt));
                    }
                    aCpt++;
                }
            }
        }
        // Now save all the multiple tie points
        for (const auto & [anIm,aVTP] : aMap)
        {
            mPhProj.SaveMultipleTieP(aVTP,anIm);
        }
    }
    //StdOut() <<  mArgv << "\n";

}
void cAppli_OriRelTripletsOfIm::GenerateVirtualTieP(const cOriTriplets* aOri3,cSaveNPoint& aSaveNP)
{
    const cOneSolOriTriplet* aBSol = aOri3->BestSol();
    const cElemBA & aEBA = aBSol->mEBA;
    tREAL8 aBestScore = std::max(aOri3->BestScore(),1e-8);

    std::vector<cPt3dr> aVP; ///< 3D points
    std::vector<tREAL8> aVW; ///< weights


    for (auto &[aConf,aPts] : aOri3->TiepMFull()->Pts())
    {

        if (aConf.size()!=3) continue;

        size_t aNbPts = aPts.mVPIm.size();
        int aNbIm = aConf.size();

        for (size_t aKPts=0; aKPts<aNbPts; aKPts+=aNbIm)
        {
            const cPt3dr* aPtrPts = aPts.mVPGround.data()+aKPts;

            auto [aRes1,aPGr] = aEBA.InterBundles(aConf,aPtrPts,1e-6);

            if (aRes1<0) continue;

            aVP.push_back(aPGr);
            aVW.push_back(1.0/(1.0 + Square(aRes1/(4.0*aBestScore))));

        }
    }

    std::vector<tPoseR> aVPoses {aBSol->mP0,aBSol->mP01,aBSol->mP02};
    std::vector<const cPerspCamIntrCalib*> aVCalib {aOri3->Calib(0),aOri3->Calib(1),aOri3->Calib(2)};
    std::vector<std::vector<cPt2dr>> aVVProj;

    if (GenerateVirtualPts(aVP,aVW,aVPoses,aVCalib,mDistribVirTPs,aVVProj))
    {
        for (const auto & aVIm : aVVProj)
            aSaveNP.AddPts(aVIm);
    }
}


void cAppli_OriRelTripletsOfIm::DoTripletOf1Image()
{
    mPhProj.DPOriRel().SetDirOutInIfNotInit();
    std::string aName3 =  mPhProj.OriRel_NameAllTripletsOf1Image(mIm1,true);
    cExtSet<cTripletName> aSet3;
    ReadFromFile (aSet3,aName3);
    std::vector<const cTripletName *> aV3;
    aSet3.PutInVect(aV3,false);

    std::vector<cDataSolOriTriplet> aVData;
    cSetSaveNPoint aSaveNP;
    for (const auto & a3 : aV3)
    {
        std::vector<std::string> aVN(a3->mNames.begin(),a3->mNames.end());
        if (mShow)
           StdOut() <<  "DoTriplet " << aVN << "\n";

        cOriTriplets * anOri3 =Do1Triplet(aVN);
        const cOneSolOriTriplet* aBSol = anOri3->BestSol();
        if (aBSol!=nullptr)
        {
            if (mGenVirtTP)
            {
               cSaveNPoint a1Conf(aVN);

               GenerateVirtualTieP(anOri3,a1Conf);

               aSaveNP.AddCondig(a1Conf);
            }
            aVData.push_back(*aBSol);
        }

        delete anOri3;
    }
    SaveInFile(aVData,mPhProj.OriRel_OrientAllTripletsOf1Image(mIm1,false));
    if (mGenVirtTP)
    {
        SaveInFile(aSaveNP,mPhProj.OriRel_NameVirtualTieP(mIm1,false));
    }
}

int cAppli_OriRelTripletsOfIm::Exe()
{
    mPhProj.FinishInit();
    mTimeSegm    = mShow ? (new cTimerSegm(this)) : nullptr ;
    mGenVirtTP = mPhProj.DPMulTieP().DirOutIsInit();

    mPhProj.AssertAtLeastOneTiePModeIsInit();

    // So that is is logged in MMVII-LogCmdModif.txt
    if (mModeCompute!=0)
       mPhProj.DPOriRel().SetDirOutInIfNotInit();

    if (mModeCompute==0)
    {
        cOriTriplets * anOri3 =Do1Triplet({mIm1,mIm2,mIm3});

        delete anOri3;
    }
    else if (mModeCompute==1)
    {
        DoTripletOf1Image();
    }
    else if (mModeCompute==2)
    {
        DoAllTriplet();
    }


    delete mTimeSegm;
    return EXIT_SUCCESS;
}


/* ====================================================== */
/*               OriPoseEstimRel3Im                       */
/* ====================================================== */

tMMVII_UnikPApli Alloc_OriRel3Im(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
   return tMMVII_UnikPApli(new cAppli_OriRelTripletsOfIm(aVArgs,aSpec,0));
}

cSpecMMVII_Appli  TheSpec_OriRel3Im
(
     "OriPoseEstimRel3Im",
      Alloc_OriRel3Im,
      "Estimate relative orientation of 3 images testing various different algorithms & configs",
      {eApF::Ori},
      {eApDT::TieP},
      {eApDT::Orient},
      __FILE__
);

/* ====================================================== */
/*               OriPoseEstimRelTripletssOf1Im            */
/* ====================================================== */

tMMVII_UnikPApli Alloc_OriRelTripletsOf1m(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
   return tMMVII_UnikPApli(new cAppli_OriRelTripletsOfIm(aVArgs,aSpec,1));
}

cSpecMMVII_Appli  TheSpec_OriRelTripletsOf1m
(
     "OriPoseEstimRelTripletssOf1Im",
      Alloc_OriRelTripletsOf1m,
      "Estimate relative orientation of all triplets of 1 image",
      {eApF::Ori},
      {eApDT::TieP,eApDT::Orient},
      {eApDT::Orient},
      __FILE__
);

/* ====================================================== */
/*               OriPoseEstimRelPairsOf1Im                */
/* ====================================================== */

tMMVII_UnikPApli Alloc_OriRelAllTriplets(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
   return tMMVII_UnikPApli(new cAppli_OriRelTripletsOfIm(aVArgs,aSpec,2));
}

cSpecMMVII_Appli  TheSpec_OriRelAllTriplets
(
     "OriPoseEstimRelAllTriplets",
      Alloc_OriRelAllTriplets,
      "Estimate relative orientation for all triplets of a file",
      {eApF::Ori},
      {eApDT::TieP},
      {eApDT::Orient},
      __FILE__
);

}; // MMVII




