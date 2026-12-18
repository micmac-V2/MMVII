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
/*                cSetSaveNPoint                       */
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
/*             cSaveNPoint                             */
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
    MMVII_INTERNAL_ASSERT_medium(aVPts.size()==mVNames.size(),"cSaveNPoint::AddPts");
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

/**
 * @brief The cPairInitOfTriplet class
 *
 * Small class for representing a pair inside a triplet, used for initialisation,
 *
 * We store the inital values (poses ...) and its position in vertex number like (0,1) (0,2) (1,2)
 */

class cPairInsideTriplet
{
    public :
        cPairInsideTriplet(int aK0,int aK1);
       // const std::vector<tPoseR> & Poses() const;

        int                  mK0;  /// num of first image , given at construction
        int                  mK1;  /// num of second image , given at construction
        int                  mK2;  /// num of third image (deduced from 2 first one)
        cCdtFinalPoseRel2Im  mCdt; /// initial value
};

cPairInsideTriplet::cPairInsideTriplet(int aK0,int aK1) :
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
         const  std::vector<cCdtPoseRel2Im> &  aVCdt, // vector of pose, often 1, but ther can exist multiple sol (planar case)
         const cPerspCamIntrCalib &aCam1,   // calibration of first image
         const cPerspCamIntrCalib &aCam2,   // calibraytion of second images
         tREAL8 aProp                       // proportion
     )
{
   size_t aNbPose = aVCdt.size();
   std::vector<std::vector<tREAL8>> aVVA(aNbPose);

   // [1] Compute in VVA, for each pose, the vector of residual
   {
       // 1.1 make the pose interfaced for AnglesInterBundles (add Identity for first image)
      std::vector<std::vector<tPoseR>> aVVPoses;
      for (const auto & aCdt : aVCdt)
      {
         std::vector<tPoseR> aVP{tPoseR::Identity(),aCdt.mPose};
         aVVPoses.push_back(aVP);
      }

      // 1.2 Compute the residual
      for (size_t aKH=0 ; aKH<aSetH.NbH() ; aKH++)
      {
          const cHomogCpleIm & aCple = aSetH.KthHom(aKH);
          cPt3dr aDir1 = aCam1.DirBundle(aCple.mP1);
          cPt3dr aDir2 = aCam2.DirBundle(aCple.mP2);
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

/**
 * @brief The cOriTriplets class
 *
 *   [0] In constructor
 *    Take as input :
 *      * 3 images Im0,Im1,Im2,
 *      * read 3 initial relative poses P01, P02, P12
 *      * read 3 internal calibration
 *      * read 3 set of tie point
 *
 *   [1]  In "ComputeSoslInit".
*     Estimate an initial relative position (in constructor), for this two
 *    relative position of pair are selected, for ex P01 and P02.   As the scale
 *    of relative pose is undetermined, some stuff has to be done to have a global
 *    coherent orientation.
 *
 *    For each point seen in 3 image (q0,q1,q2) , we can estimate the scale by the following
 *    computation :
 *     * using q0,q1 and P01, we can estimage the ground coordinate Q
 *     * the bundle seeing Q in image 2, cross Q  and has a direction given by P02
 *     * it "pseudo" insersect  the base of P02, at an absisce S, which is an estimation of the scale
 *
 *    We have to take care of the two pose that are used. It can happen that one of the pair has very
 *    few point (or that they are located in the same region of the image), we must avoid this pair. It's
 *    quite current with triplet of aerial acquisition.  The "GetPairUnused" compute the pair to be omitted
 *    in this initialization.
 *
 *
 *    [2] In "RefineSolsInit"
 *    Make a refinement of all initial solution us, then compute the best solution.
 *
 *    [3] In "RefineBestSol"
 *    Make a refinment of the best solution using growing sets of tie point.
 *
 */


class cOriTriplets : public cMemCheck
{
   public :
            typedef std::vector<tPoseR>* tPtrVPoses;

            /** during the construction select the best combination for inita
             *  (there can be between 1 and 4 due number of sol in pairs) */

            cOriTriplets
            (
                 std::vector<std::string>,
                 const cPhotogrammetricProject &,
                 const cPt2dr& aRanTrR,
                 const std::vector<tPoseR> & aVPoseRef,
                 bool Show,
                 cTimerSegm  *,
                int aOriInitUnused = -1
            );


            /// Compute the initial poses of different combinations
            void ComputeSoslInit(const cPt2di & aForceKP);

            /// Make  adjusment with small set on all initial solution
            void RefineSolsInit(int aNbIterInit);

            /// Once Best sol is initialised make several adjusment
            void RefineBestSol(int aNbFull);

            /// Several memory to free
            ~cOriTriplets();

            /// Accessor
            const cOneSolOriTriplet * BestSol() const {return mBestSol;}
            /// false if too few 3-image points to compute a solution
            bool IsOk() const {return mOk;}
            /// Accessor
            tREAL8 BestScore() const {return  mBestSol->mScore;}
            /// Accessor
            const cComputeMergeMulTieP * TiepMFull() const {return  mTiepMFull;}
           /// Accessor
            const cPerspCamIntrCalib* Calib(int aK) const  {  return mVCalibs[aK];}
            /// Accessor
            cPerspCamIntrCalib* Calib(int aK) {  return mVCalibs[aK];}



   private :

            cOriTriplets(const cOriTriplets &) = delete;

            /// If >=0 return value "forced", else return value with minimmal tie-p
            int GetPairUnused(int aValue) const;

            /// Compute Dir bundles in PGrounds, retunr triple point bundles
            const std::vector<cPt3dr> * ComputeDirBundles(cComputeMergeMulTieP * ) const;

            /// Add a sollution corresponding to relative poses
            void Add1SolInitial(const std::string & aMsg,const tPoseR& aPose0,const tPoseR&aPose1,const tPoseR& aPose2);

            /// read pose estimation on disk, and add its nums in the triplet
            cPairInsideTriplet *  ReadPoseRel(int aK1,int aK2) const;

            /// given a triplet point compute the scale of a pose coherent to have a 3 intersection
            tREAL8 ComputeLambdaFrom3P(const std::vector<tPoseR> &,const cPt3dr* aTab3Pt) const;

            /// make the refine (BA) of one solution with one tie-p
            void OneIterSol(const cComputeMergeMulTieP&,cOneSolOriTriplet &) const;

            const cPhotogrammetricProject&      mPhProj;

            std::vector<std::string>            mVNames;  ///< Names of 3 images
            std::vector<cPairInsideTriplet *>   mVVPoses; ///< 3 Pair of initial sol


            /// Num of the pair unused for init 0<-> 01,  1 <-> 02,  2 <->12
            int                                mNumPairUnused ;

            const cPairInsideTriplet *         mVPA; /// Firt pair used for init
            const cPairInsideTriplet *         mVPB; /// Second pair used for init

            /// Vector of calibration associated to each image
            std::vector<cPerspCamIntrCalib*>   mVCalibs;

            /// Full set of tie points, used for final refinement
            cComputeMergeMulTieP *             mTiepMFull;
            /// Average, use for intermediar refinement
            cComputeMergeMulTieP *             mTiepMAvg;
            /// Small used for selection of combination, and first iteration
            cComputeMergeMulTieP *             mTiepMSmall;


            tREAL8                             mFocMoy;   ///< Avg foc, used for printing residuak in ~ pixrl
            tREAL8                             mBestScoreInit; ///< Best Score after init, used for weighting

            /// store all the solution (before selection of the "best")
            std::vector<cOneSolOriTriplet*>    mVSols;

            /** Best solution , init at end of constructor, after first iteration of bundle with "small" set ,
             *   selecte among possible multiple init , then refined */
            cOneSolOriTriplet *                mBestSol;
            bool                               mOk;  ///< false if too few 3-image points (no solution computed)

            cPt2dr                             mRandTrR;  ///< Randomization of solution (tuning)
            const std::vector<cPt3dr> *        mVP3;      ///< Vector of 3 point, used for scale estimation
            std::vector<tPoseR>                mVPosesRef;   ///< possible reference poses (tuning)
            bool                               mWithPoseRef;  ///< Do we have refernce poses
            bool                               mShow;         ///< Do we print detail
            cTimerSegm*                        mTimeSegm;     ///< Timing
};



cOriTriplets::cOriTriplets
(
        std::vector<std::string> aVN,
        const cPhotogrammetricProject & aPhProj,
        const cPt2dr & aRanTrR,
        const std::vector<tPoseR> & aVPoseRef,
        bool                        Show,
        cTimerSegm  *               aTimeS,
    //    int                         ,// aNbIterInit,
    //    const cPt2di    &           ,// aForceKP,
        int                         aDefOriInitUnused

) :
    mPhProj        (aPhProj),
    mVNames        (aVN),
    mVVPoses       ({ReadPoseRel(0,1),ReadPoseRel(0,2),ReadPoseRel(1,2)}),
    mNumPairUnused (GetPairUnused(aDefOriInitUnused)),
    mVPA           (mVVPoses.at((mNumPairUnused+1)%3)),
    mVPB           (mVVPoses.at((mNumPairUnused+2)%3)),


    mFocMoy    (0.0),
    mBestScoreInit (1e10),
    mBestSol   (nullptr),
    mOk        (true),
    mRandTrR   (aRanTrR),
    mVP3       (nullptr),
    mVPosesRef (aVPoseRef),
    mWithPoseRef (mVPosesRef.size()==3),
    mShow        (Show),
    mTimeSegm    (aTimeS)
{

    if (mShow)
        StdOut() << "NumPair unused at init=" << mNumPairUnused
                // << std::vector<cPt2di>{{0,1},{0,2}}[1]
                 << "\n";

    //  ---------------- Read internal calibs & compute avg foc ------------------
    for (const auto & aName :  mVNames)
    {
        mVCalibs.push_back(mPhProj.InternalCalibFromImage(aName));
        mFocMoy += mVCalibs.back()->F();
    }
    mFocMoy /= mVCalibs.size();

    cAutoTimerSegm aTSFH(mTimeSegm,"InitHom");
    // ----- read homologous points by pair, and filter them of pose residual -------------
    cMemoryInterfImportHom aMIIH;


    for (const auto & aPairInit : mVVPoses)
    {
        const std::string & aN1 = mVNames.at(aPairInit->mK0);
        const std::string & aN2 = mVNames.at(aPairInit->mK1);

        cSetHomogCpleIm aSetH;
        int aNbInit;
        mPhProj.ReadHomolMultiSrce(aNbInit,aSetH,aN1,aN2);

        MMVII_INTERNAL_ASSERT_always(aNbInit!=0,"No source for homologous point");
        FilterHomOnPropResidualAng(aSetH,aPairInit->mCdt.mVCdt, *mVCalibs.at(aPairInit->mK0),*mVCalibs.at(aPairInit->mK1),0.85);
        aMIIH.Add(aSetH,aN1,aN2);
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
        mOk = false;
        return;
    }

    MMVII_INTERNAL_ASSERT_always((mVP3->size()%3)==0,"Bad size for aVP3 in cOriTriplets ");
}

void cOriTriplets::ComputeSoslInit(const cPt2di & aForceKP)
{
    cAutoTimerSegm aTS_IS(mTimeSegm,"InitSol");

    //  Now compute the initial solution using the two set of pair selected

    for (size_t aKSolA=0 ; aKSolA<mVPA->mCdt.mVCdt.size() ; aKSolA++)
    {
        for (size_t aKSolB=0 ; aKSolB<mVPB->mCdt.mVCdt.size() ; aKSolB++)
        {
             if (   (!IsInit(&aForceKP)) || (aForceKP == cPt2di(aKSolA,aKSolB)) )
             {
                const tPoseR & aPoseA = mVPA->mCdt.mVCdt.at(aKSolA).mPose;
                const tPoseR & aPoseB = mVPB->mCdt.mVCdt.at(aKSolB).mPose;
                std::string aMsg = "KP_AB:" + ToStr(aKSolA) +  ToStr(aKSolB);

                if (mNumPairUnused==0)
                {
                    //  0->1  is unused for init
                    // We have A=0->2  and B=1->2
                    // We set Im2  to identity
                    // Pose of Im0 is computed by inverting  A=0->2
                    // Pose of Im1 is computed by inverting  B=1->2

                    Add1SolInitial(aMsg,aPoseA.MapInverse(),aPoseB.MapInverse(),tPoseR::Identity());   //
                }
                else if (mNumPairUnused==1)
                {
                    // 0->2  is unused for init
                    // We have  A=1->2 and B=0->1
                    // we set Im1 to identity
                    // Pose of Im0 is computed by inverting  B=0->1
                    // Pose of Im2 is given by A=1->2

                    Add1SolInitial(aMsg,aPoseB.MapInverse(),tPoseR::Identity(),aPoseA);
                }
                else if (mNumPairUnused==2)
                {
                    //  1->2 is unused for init
                    // We have A=0->1   B=0->2
                    // We set Im0 to identity
                    // Pose of Im1 is given by A=0->1
                    // Pose of Im2 is given by B=0->2

                    Add1SolInitial(aMsg,tPoseR::Identity(),aPoseA,aPoseB);
                }
             }
        }

    }


    MMVII_INTERNAL_ASSERT_always(!mVSols.empty(),"No Sol in cOriTriplets");
}

void cOriTriplets::RefineSolsInit( int aNbIterInit)
{

    // Now make some iteration with "small" set of tie-p and select the best solution
    // of possible multiple init

    cAutoTimerSegm aTS_BA(mTimeSegm,"BundleAdj");

    if (mShow)
       StdOut() << Color::title <<  "\n---------  Begin Iter all sol, TieP Small ---------------------------\n" << Color::end;

    cWhichMin<cOneSolOriTriplet*,tREAL8> aWMin;

    for (int aNbIter=0 ; aNbIter<aNbIterInit ; aNbIter++)
    {
        aWMin.Reset();
        if (mShow)
           StdOut() << Color::sub_title <<  "---------   One Iter ---------------------------\n" << Color::end;
       // cWhichMin<cOneSolOriTriplet*,tREAL8> aWMin;
        for (const auto & aPtrSol : mVSols)
        {
            OneIterSol(*mTiepMSmall,*aPtrSol);
            aWMin.Add(aPtrSol,aPtrSol->mScore);
        }
    }
    mBestSol = aWMin.IndexExtre();
}


void cOriTriplets::RefineBestSol(int aNbFull)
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
    DeleteAllAndClear(mVVPoses);
}

int cOriTriplets::GetPairUnused(int aDef) const
{
    if (aDef>=0)
        return aDef;

    cWhichMin<int,tREAL8> aWMax;
    for (size_t aK3 = 0 ; aK3<mVVPoses.size() ; aK3++)
        aWMax.Add(aK3,mVVPoses.at(aK3)->mCdt.mNbPts);

    return aWMax.IndexExtre();
}


const std::vector<cPt3dr> * cOriTriplets::ComputeDirBundles(cComputeMergeMulTieP * aMTP ) const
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
            int aKIm = aKPts%aNbIm; //  mVCalibs.at(aConf.at(aKIm)).
            aPts.mVPGround.push_back(mVCalibs.at(aConf.at(aKIm))->DirBundle(aPts.mVPIm.at(aKPts)));
        }
        if (aConf.size()==3)
            aVP3 = & aPts.mVPGround;
    }
    return aVP3;
}



 cPairInsideTriplet *  cOriTriplets::ReadPoseRel(int aK1,int aK2) const
{
    std::string aNI1 = mVNames.at(aK1);
    std::string aNI2 = mVNames.at(aK2);
    MMVII_INTERNAL_ASSERT_always(aNI1<aNI2,"ReadPoseRel non ordered");


    std::string aName =  mPhProj.OriRel_NameOriPair2Images(aNI1,aNI2,true);

    cPairInsideTriplet * aResult = new cPairInsideTriplet(aK1,aK2);
    ReadFromFile(aResult->mCdt,aName);

    return aResult;
}

bool QuasiParallelSegs(const tSeg3dr & aS1,const tSeg3dr & aS2,tREAL8 aEps)
{
    cPt3dr aV1 = aS1.V12();
    cPt3dr aV2 = aS2.V12();
    return Norm2(aV1^aV2) <= aEps * Norm2(aV1) * Norm2(aV2);
}

bool LambdaThirdCenter
    (
        tREAL8 & aLambda,
        const tPoseR & aPoseAB,
        const tPoseR & aPoseAC,
        const cPt3dr & aDirA,
        const cPt3dr & aDirB,
        const cPt3dr & aDirC
        )
{
    tSeg3dr aBundA(cPt3dr(0,0,0),aDirA);
    tSeg3dr aBundB(aPoseAB.Tr(),aPoseAB.Value(aDirB));
    if (QuasiParallelSegs(aBundA,aBundB))
        return false;
    cPt3dr aCoeff;
    cPt3dr aPGround = BundleInters(aCoeff,aBundA,aBundB);

    // X TrAC + Y RAC(DirC) = PGround
    tSeg3dr aLineAC(cPt3dr(0,0,0),aPoseAC.Tr());
    tSeg3dr aBundC(aPGround,aPGround+aPoseAC.Rot().Value(aDirC));
    if (QuasiParallelSegs(aLineAC,aBundC))
        return false;
    BundleInters(aCoeff,aLineAC,aBundC);

    aLambda = aCoeff.x();
    return std::isfinite(aLambda);
}

tREAL8 cOriTriplets::ComputeLambdaFrom3P
    (
            const std::vector<tPoseR> & aVPose,
            const cPt3dr* aDataPt
    ) const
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
    // mVLambda2.push_back(aCoeff.x());

     return aCoeff.x();
}

void cOriTriplets::Add1SolInitial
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

    // compute all the possible lambdas
    std::vector<tREAL8> aVLambda;
    for (size_t aKPt=0 ; aKPt<mVP3->size() ; aKPt+=3 )
    {
         aVLambda.push_back(ComputeLambdaFrom3P(aVPose,mVP3->data()+aKPt));
    }

    // estimate lambda and set the value of Pose(2)
    tREAL8 aL2 = NonConstMediane(aVLambda);
    aVPose.at(mVPA->mK2) = tPoseR(aVPose.at(mVPA->mK2).Tr()*aL2,aVPose.at(mVPA->mK2).Rot());

    // Make P0=Id en base=1 (used to be required by bundle)
    NormalizePosesRef(aVPose);


    // Add a new solution
    mVSols.push_back(new cOneSolOriTriplet(aMsg,aVPose));
    cOneSolOriTriplet & aSol = * mVSols.back();
    const cElemBA & anEBA = aSol.mEBA;

    [[maybe_unused]] int aNbNeg=0;

    // ---- compute the vector of residual ------------------------------
    std::vector<tREAL8> aVRes;
    for ( const auto & [aConf,aPts] : mTiepMSmall->Pts())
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
               // aNbNeg++;
            }
        }
    }
   // StdOut() << "NBNEG=" << aNbNeg << "\n";

    // memorize the residual of thi sol, and update best residus
    aSol.mScore =  RankWeigthedAverage(aVRes,1.0,false);
    aSol.mNbPts3  = int(aVRes.size());
    UpdateMin(mBestScoreInit,aSol.mScore );
}



void cOriTriplets::OneIterSol(const cComputeMergeMulTieP& aMTP,cOneSolOriTriplet & aSol) const
{
  cElemBA & anEBA = aSol.mEBA;
  cWeightAv<tREAL8> aResWAvg;

  int aNb3 = 0;
  int aNb2 = 0;

  for (const  auto & [aConf,aPts] : aMTP.Pts())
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

         // We separate the weight of scoring and the weight of adjustment,
         //  for adjsutement we are rather strict with outlayer, for average
         // we make a softer penalization, because else, in some complicated case
         // with few outlayer it select the bad solution

          if (aRes1 <0)
          {
              // conventionnaly, res can be <0 is intersction is vey unstable

          }
          else
          {
             tREAL8 aWScore =  std::pow(aNbIm,4.0) / (1.0 + std::sqrt(aRes1/(4.0*mBestScoreInit)));
             tREAL8 aWBA =   aNbIm / (1.0 + Square(aRes1/(4.0*mBestScoreInit)));

             tREAL8 aRes2 = anEBA.AddHom_NCam(aConf,aPtrPts,aPGr,aWBA);
             aResWAvg.Add(aWScore,aRes2);
          }

      }
  }

  anEBA.OneIter(1e-5);
  aSol.mScore = aResWAvg.Average();

  if (mShow)
  {
      StdOut() << "   * "
              << "OneIterSol  "  << aSol.mMsg
              << " Best:"  << mBestScoreInit * mFocMoy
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

        void GenerateVirtualTieP(const cOriTriplets*,cSaveNPoint&) const;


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
    mNbFull         (1)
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

    cOriTriplets * anOri3 = new cOriTriplets(a3Names,mPhProj,mRanTrR,aVPoseRef,mShow,mTimeSegm,mOriInitUnused);
    if (! anOri3->IsOk())
        return anOri3;  // BestSol()==nullptr, skipped by caller
    anOri3->ComputeSoslInit(mForceKP);
    anOri3->RefineSolsInit(mNbIterInit);
    anOri3->RefineBestSol(mNbFull);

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
void cAppli_OriRelTripletsOfIm::GenerateVirtualTieP(const cOriTriplets* aOri3,cSaveNPoint& aSaveNP) const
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




