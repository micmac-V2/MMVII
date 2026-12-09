#include "cMMVII_Appli.h"
#include "MMVII_Geom3D.h"
#include "MMVII_PCSens.h"

/**
   \file Ecartometry.cpp

   \brief Relative motion of plate B, in the frame of plate A supposed fixed, between a reference
   date and other dates; poses of the same camera are known w.r.t. A (OriA) and B (OriB).
 */

namespace MMVII
{

class cAppli_Ecartometry : public cMMVII_Appli
{
public :
    cAppli_Ecartometry(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli &);
    int Exe() override;
    cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override;
    cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override;

private :
    /// Pose B<-A for one image, false if a pose is missing
    bool PoseBA(const std::string & aNameIm,tPoseR & aPose);

    cPhotogrammetricProject  mPhProj;
    std::string              mSpecImIn;  ///< pattern or file of the images
    int                      mKRef;      ///< rank, in the list of images, of the reference image
    std::string              mOriB;
    cDirsPhProj *            mDirOriB;
};

cAppli_Ecartometry::cAppli_Ecartometry(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec) :
    cMMVII_Appli  (aVArgs,aSpec),
    mPhProj       (*this),
    mKRef         (0),
    mDirOriB      (nullptr)
{
}

cCollecSpecArg2007 & cAppli_Ecartometry::ArgObl(cCollecSpecArg2007 & anArgObl)
{
    return    anArgObl
           << Arg2007(mSpecImIn,"Pattern/file for images (in time order)",{{eTA2007::MPatFile,"0"},{eTA2007::FileDirProj}})
           << Arg2007(mKRef,"Rank (from 0) of the reference image in the list")
           << mPhProj.DPOrient().ArgDirInMand("Orientation of plate A")
           << Arg2007(mOriB,"Orientation of plate B",{{eTA2007::Input},{eTA2007::Orient}})
        ;
}

cCollecSpecArg2007 & cAppli_Ecartometry::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
    return anArgOpt;
}

bool cAppli_Ecartometry::PoseBA(const std::string & aNameIm,tPoseR & aPose)
{
    cSensorCamPC * aCamA = mPhProj.ReadCamPC(aNameIm,true,SVP::Yes);
    cSensorCamPC * aCamB = mPhProj.ReadCamPC(*mDirOriB,aNameIm,true,SVP::Yes);
    if ((aCamA==nullptr) || (aCamB==nullptr))
    {
        StdOut() << "Missing pose for " << aNameIm << ", skipped" << std::endl;
        return false;
    }
    //  P_{B<-A} = P_{B<-C} o P_{A<-C}^-1
    aPose = aCamB->Pose() * aCamA->Pose().MapInverse();
    return true;
}

int cAppli_Ecartometry::Exe()
{
    mPhProj.FinishInit();
    mDirOriB = mPhProj.NewDPIn(eTA2007::Orient,mOriB);

    const std::vector<std::string> & aVNames = VectMainSet(0);
    MMVII_INTERNAL_ASSERT_User((mKRef>=0) && (mKRef<int(aVNames.size())),eTyUEr::eBadOptParam,
                               "rank of the reference image " + ToStr(mKRef) + " is outside the list of " + ToStr(int(aVNames.size())) + " images");

    tPoseR aPBA0 = tPoseR::Identity();
    MMVII_INTERNAL_ASSERT_User(PoseBA(aVNames.at(mKRef),aPBA0),eTyUEr::eMissingInput,
                               "no pose, in the initial or in the second orientation, for the reference image " + aVNames.at(mKRef));

    // Motion of B in the frame of A, between each image and the reference one
    std::vector<int>   aVRank;
    std::vector<tREAL8>   aVWeight;
    std::vector<tREAL8>   aVSign;
    std::vector<cPt3dr>   aVDir;



    std::vector<tPoseR> aVMotion;
    cWeightAv<tREAL8,cPt3dr> aAvgDir;


    cTplBoxOfPts<tREAL8,3> aBox;

    for (int aJ=0 ; aJ<int(aVNames.size()) ; aJ++)
    {
        tPoseR aPBAt = tPoseR::Identity();
        if ((aJ!=mKRef) && PoseBA(aVNames.at(aJ),aPBAt))
        {
            aVRank.push_back(aJ);
            aVMotion.push_back(aPBA0 * aPBAt.MapInverse());
            cPt3dr aTr = aVMotion.back().Tr();
            aBox.Add(aTr);

            aVWeight.push_back(std::abs(aJ-mKRef));
            aVSign.push_back((aJ>mKRef) ? 1 : -1);
            aVDir.push_back(VUnit(aTr)*aVSign.back());

            aAvgDir.Add(aVWeight.back(),aVDir.back());
        }
    }
    MMVII_INTERNAL_ASSERT_User(!aVRank.empty(),eTyUEr::eNotEnoughData,"no image other than the reference has a pose in both orientations");
    cPt3dr aDirAvg = VUnit(aAvgDir.Average());

    cWeightAv<tREAL8> aAvgL;
    for (size_t aI=0 ; aI<aVRank.size() ; aI++)
    {
        tREAL8 aLambda = Norm2( aVMotion.at(aI).Tr()) /   aVWeight.at(aI);
        aAvgL.Add(aVWeight.at(aI),aLambda);
    }
    tREAL8 aLambda = aAvgL.Average();

    std::string aIdReport = "Ecartometry_" + mPhProj.DPOrient().DirIn() + "_" + mOriB;
    InitReportCSV(aIdReport,"csv",false,{"Image","Tx","Ty","Tz","DifTx","DifTy","DifTz","Angle"});

    for (size_t aI=0 ; aI<aVRank.size() ; aI++)
    {
        cPt3dr aTrReal =  aVMotion.at(aI).Tr();
        cPt3dr aTrFit = aDirAvg * (aLambda * (aVRank.at(aI)-mKRef));
        cPt3dr aDif = aTrReal-aTrFit;
        tREAL8 anAngle = aVMotion.at(aI).Rot().Angle();
        StdOut()  << aVNames.at(aVRank.at(aI)) << " DifTr="     <<  aDif
                  << " Angle=" << anAngle << "\n";
        AddOneReportCSV(aIdReport,{aVNames.at(aVRank.at(aI)),ToStr(aTrReal.x()),ToStr(aTrReal.y()),ToStr(aTrReal.z()),
                                   ToStr(aDif.x()),ToStr(aDif.y()),ToStr(aDif.z()),ToStr(anAngle)});
    }



    return EXIT_SUCCESS;
}

/* ==================================================== */

tMMVII_UnikPApli Alloc_Ecartometry(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
    return tMMVII_UnikPApli(new cAppli_Ecartometry(aVArgs,aSpec));
}

cSpecMMVII_Appli  TheSpec_Ecartometry
    (
        "OriEcartometry",
        Alloc_Ecartometry,
        "Relative motion of plate B (plate A fixed) between a reference image and the other images",
        {eApF::Ori},
        {eApDT::Orient},
        {eApDT::None},
        __FILE__
    );

}; // MMVII
