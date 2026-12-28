//#include "MMVII_BundleAdj.h"
#include "../Graphs/ArboTriplets.h"

//#include <regex>

/**
   \file HierarchSfm.cpp

   \brief Hierarchical Structure-from-Motion Using Triplet Graphs
          (tree hierarchy from the graph, then BA along the tree)

*/

namespace MMVII
{


/* ********************************************************** */
/*                                                            */
/*                     cAppli_HierarchSfm                     */
/*                                                            */
/* ********************************************************** */

class cAppli_HierarchSfm : public cMMVII_Appli
{
    public:
        cAppli_HierarchSfm(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec);


        int Exe() override;
        cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override ;
        cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override ;

        static void BenchHierarchBA(cTimerSegm * aTS,
                           bool         PerfInter,
                           bool         isSubVert);

    private:
        cPhotogrammetricProject   mPhProj;
        std::string               mPatImIn;
        bool                      mDoCheck;
        tREAL8                    mWBalance;
        std::vector<tREAL8>       mViscPose;      ///< regularization on poses in BA
        tREAL8                    mLVM;           ///< levenberg-marquadt
        tREAL8                    mSigmaAtt;
        tREAL8                    mThrs;
        tREAL8                    mCycleThr;   ///< max disagreement with the consensus, degrees
        tREAL8                    mSigmaTri;
        int                       mNbIterBA;

        bool                      mVerbose;

};

cAppli_HierarchSfm::cAppli_HierarchSfm(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec) :
    cMMVII_Appli (aVArgs,aSpec),
    mPhProj      (*this),
    mDoCheck     (true),
    mWBalance    (1.0),
    mViscPose    ({-1,-1}),
    mLVM         (1e-7),
    mSigmaAtt    (1.0),
    mThrs     (10.0),
    mCycleThr (3),
    mSigmaTri (1.0),
    mNbIterBA    (5),
    mVerbose    (false)
{}

cCollecSpecArg2007 & cAppli_HierarchSfm::ArgObl(cCollecSpecArg2007 & anArgObl)
{
    return anArgObl
           << Arg2007(mPatImIn,"Pattern/file for images",{{eTA2007::MPatFile,"0"},{eTA2007::FileDirProj}})
           <<  mPhProj.DPOriRel().ArgDirInMand("Input relative orientations (triplets)")
           <<  mPhProj.DPOrient().ArgDirInMand("Input calibration folder")
           <<  mPhProj.DPOrient().ArgDirOutMand("Global orientation output directory")
        ;
}

cCollecSpecArg2007 & cAppli_HierarchSfm::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
    return    anArgOpt
           << cHeaderSectionArg("Input features")
           <<  mPhProj.DPMulTieP().ArgDirInOpt("","Input features (multiple tie-points format)")
           <<  mPhProj.DPTieP().ArgDirInOpt("","Input features (per-pair format)")
           <<  mPhProj.DPGndPt2D().ArgDirInOpt("","Input features (image measurements format)")

           << cHeaderSectionArg("Advanced options")
           <<  AOpt2007(mViscPose,"ViscPose","Regularization on poses for BA: [SigmaTr,SigmaRot]",{eTA2007::HDV})
           <<  AOpt2007(mLVM,"LVM","Levenberg-marquadt regularization",{eTA2007::HDV})
           <<  AOpt2007(mNbIterBA,"NbIterBA","Number of iteration in BA refinement",{eTA2007::HDV})

           << cHeaderSectionArg("Tuning")
           <<  AOpt2007(mSigmaAtt,"SigmaAtt","Reference sigma for tie-points; the BA anneals from 4*m*SigmaAtt down to 2*sqrt(m)*SigmaAtt, m adapting to node quality",{eTA2007::Tuning})
           <<  AOpt2007(mThrs,"Thrs","Reference outlier threshold",{eTA2007::Tuning})
           << AOpt2007(mCycleThr,"CycleThr","Max inconsistency (deg) with neighbouring triplets, 0=no filter",{eTA2007::HDV,eTA2007::Tuning})
           <<  AOpt2007(mSigmaTri,"SigmaTri","Sigma for triplet-quality weighting in the merge (default: same as SigmaAtt)",{eTA2007::Tuning})


           << cHeaderSectionArg("Testing")
           <<  mPhProj.DPOrient().ArgDirInOpt("","Ground truth input orientation directory",{eTA2007::Tuning})
           <<  AOpt2007(mVerbose,"Verbose","More messages prints",{eTA2007::Tuning,eTA2007::HDV})
        ;
}



int cAppli_HierarchSfm::Exe()
{

    mPhProj.FinishInit();


    cAutoTimerSegm  aATS(TimeSegm(),"Read motions");
    std::vector<std::string> aSetIm = VectMainSet(0);
    std::vector<cDataSolOriTriplet> a3Set = mPhProj.ReadAllTriplets(aSetIm);

    //  drop triplets whose own estimation did not converge : they still shape the tree through
    //  mCostInit2Ori even when the merge weighting later gives them ~0
    static constexpr tREAL8 TheMaxScoreKeep = 20.0;   // x ErrAtProp(0.75)

    //  a first pass only to set the cut, since the cut itself is expressed in units of the quantile
    cStdStatRes aPreStats;
    for (auto & aT : a3Set) aPreStats.Add(aT.mScore);
    tREAL8 aSMax = TheMaxScoreKeep*std::max(1.0,aPreStats.ErrAtProp(0.75));
    a3Set.erase(std::remove_if(a3Set.begin(),a3Set.end(),
                               [aSMax](const cDataSolOriTriplet & aT){return aT.mScore>aSMax;}),
                a3Set.end());

    //  drop triplets that disagree with the other triplets sharing their image pairs :
    //  coherent mismatches on repeated structure, which mScore cannot see
    if (mCycleThr>0)
        FilterTripletsByCycleConsistency(a3Set,mCycleThr,IsInit(&mVerbose) ? mVerbose : false);

     // pre-calculate max and median 'quality' scores over all triplets
    cStdStatRes aQScoreStats;
    for (auto & aT : a3Set) aQScoreStats.Add(aT.mScore);

    // set MakeArboTriplet config parameters
    cMakeArboTripletCfg aCfg;
    aCfg.mVerbose = IsInit(&mVerbose) ? mVerbose : false;
    aCfg.mLVM      = mLVM;
    aCfg.mNbIterBA = mNbIterBA;
    aCfg.mSigmaAtt = IsInit(&mSigmaAtt) ? mSigmaAtt : std::max(2.0,2.0*aQScoreStats.ErrAtProp(0.75));
    aCfg.mThrs  = IsInit(&mThrs)  ? mThrs  : std::max(10.0,4.0*aQScoreStats.ErrAtProp(0.75));
    aCfg.mSigmaTri = IsInit(&mSigmaTri) ? mSigmaTri
                                        : std::max(1.0,aQScoreStats.ErrAtProp(0.75));
    if (IsInit(&mViscPose))
        aCfg.mViscPose = mViscPose;


    TimeSegm().SetIndex("cMakeArboTriplet");
    cMakeArboTriplet  aMk3(a3Set,mDoCheck,mWBalance,mPhProj,*this,aCfg);


    if (mPhProj.DPMulTieP().DirInIsInit())
    {
        aMk3.TPFolder() = mPhProj.DPMulTieP().DirIn();
        aMk3.InitTPtsStruct(mPhProj.DPMulTieP().DirIn(),aSetIm);
    }
    else if (mPhProj.DPTieP().DirInIsInit())
    {
        aMk3.TPFolder() = mPhProj.DPTieP().DirIn();
        aMk3.InitTPtsStruct(mPhProj.DPTieP().DirIn(),aSetIm);
    }
    else if (mPhProj.DPGndPt2D().DirInIsInit())
    {
        // Build cComputeMergeMulTieP from pairwise cSetMesPtOf1Im matches (named GCP/target points)
        std::vector<std::string> aSortedIm = aSetIm;
        std::sort(aSortedIm.begin(), aSortedIm.end());

        cMemoryInterfImportHom aMIIH;
        for (size_t aK1=0; aK1<aSortedIm.size(); aK1++)
        {
            cSetMesPtOf1Im * aSetM1 = mPhProj.RemanentLoadMeasureIm(aSortedIm[aK1]);
            if (!aSetM1) continue;
            for (size_t aK2=aK1+1; aK2<aSortedIm.size(); aK2++)
            {
                cSetMesPtOf1Im * aSetM2 = mPhProj.RemanentLoadMeasureIm(aSortedIm[aK2]);
                if (!aSetM2) continue;
                cSetHomogCpleIm aCpleH;
                aCpleH.AddPairSet(*aSetM1,*aSetM2);
                if (aCpleH.NbH() > 0)
                    aMIIH.Add(aCpleH,aSortedIm[aK1],aSortedIm[aK2]);
            }
        }
        aMk3.InitTPtsStruct(new cComputeMergeMulTieP(aSortedIm,&aMIIH));
    }


    TimeSegm().SetIndex("MakeGraphPose");
    aMk3.MakeGraphPose();

    TimeSegm().SetIndex("InitialiseCalibs");
    aMk3.InitialiseCalibs();

    TimeSegm().SetIndex("PoseRef");
    aMk3.DoPoseRef();

    TimeSegm().SetIndex("MakeCnxTriplet");
    aMk3.MakeCnxTriplet();

    TimeSegm().SetIndex("TripletWeighting");
    aMk3.MakeWeightingGraphTriplet();

    TimeSegm().SetIndex("ComputeArbor");
    aMk3.ComputeArbor();

    aMk3.SaveGlobSol();

    if (mVerbose) aMk3.ShowStat();
    if (mVerbose) aCfg.Show();

    return EXIT_SUCCESS;
}

tMMVII_UnikPApli Alloc_HierarchSfm(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
    return tMMVII_UnikPApli(new cAppli_HierarchSfm(aVArgs,aSpec));
}

cSpecMMVII_Appli  TheSpec_HierarchSfm
    (
        "OriPoseEstimGlobHierarchical",
        Alloc_HierarchSfm,
        "Construct global orientation from a graph of relative motions",
        {eApF::Ori},
        {eApDT::Ori},
        {eApDT::Orient},
        __FILE__
        );

}; // namespace MMVII
