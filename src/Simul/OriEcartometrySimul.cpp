#include "cMMVII_Appli.h"
#include "MMVII_Geom3D.h"
#include "MMVII_PCSens.h"
#include "MMVII_MeasuresIm.h"

/**
   \file OriEcartometrySimul.cpp

   \brief Simulation of image measures of GCP for testing OriEcartometry : plate B moves (plate A fixed),
   the camera, common to both plates, is randomly perturbed for each image.
 */

namespace MMVII
{

class cAppli_EcartometrySimul : public cMMVII_Appli
{
public :
    cAppli_EcartometrySimul(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli &);
    int Exe() override;
    cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override;
    cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override;

private :
    /// One target of a plate : name, 3D coordinates in the frame of the plate
    struct cTarget
    {
        std::string mName;
        cPt3dr      mP3;
    };

    /// Load 3D/2D measures of the reference image, estimate the pose by space resection
    tPoseR  InitPlate(const std::string & aDir3D,const std::string & aDir2D,bool IsA,std::vector<cTarget> &);
    /// Project the targets, add noise, filter points out of image, save in aDirOut
    int  ExportPlate(const cSensorCamPC &,const std::vector<cTarget> &,const std::string & aDirOut);

    cPhotogrammetricProject  mPhProj;
    std::string              mSpecImIn;      ///< pattern or file of the images (in time order)
    std::string              mDirGCP3D_B;
    std::string              mDirMes2D_B;
    std::string              mDirOut_B;
    std::string              mNameRefIm;     ///< reference image, by default the first
    std::string              mNameIm;        ///< name of the image being simulated
    cPt3dr                   mTr;            ///< translation of B between two successive images
    tREAL8                   mW;             ///< amplitude of random rotation of B (rad)
    tREAL8                   mAmplCamT;      ///< amplitude of random translation of camera
    tREAL8                   mAmplCamR;      ///< amplitude of random rotation of camera (rad)
    tREAL8                   mSigmaIm;       ///< noise on image measures (pixel)
    cPerspCamIntrCalib *     mCalib;
};

cAppli_EcartometrySimul::cAppli_EcartometrySimul(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec) :
    cMMVII_Appli  (aVArgs,aSpec),
    mPhProj       (*this),
    mTr           (0.002,0.0,0.0),
    mW            (0.0),
    mAmplCamT     (0.1),
    mAmplCamR     (0.05),
    mSigmaIm      (0.0),
    mCalib        (nullptr)
{
}

cCollecSpecArg2007 & cAppli_EcartometrySimul::ArgObl(cCollecSpecArg2007 & anArgObl)
{
    return    anArgObl
           << Arg2007(mSpecImIn,"Pattern/file for images (in time order, define number and names of simulated images)",
                      {{eTA2007::MPatFile,"0"},{eTA2007::FileDirProj}})
           << mPhProj.DPOrient().ArgDirInMand("Input calibration")
           << mPhProj.DPGndPt3D().ArgDirInMand("3D GCP of plate A")
           << mPhProj.DPGndPt2D().ArgDirInMand("2D measures of plate A in reference image")
           << mPhProj.DPGndPt2D().ArgDirOutMand("Output 2D measures of plate A")
           << Arg2007(mDirGCP3D_B,"3D GCP of plate B",{{eTA2007::Input},{eTA2007::ObjCoordWorld}})
           << Arg2007(mDirMes2D_B,"2D measures of plate B in reference image",{{eTA2007::Input},{eTA2007::ObjMesInstr}})
           << Arg2007(mDirOut_B,"Output 2D measures of plate B",{{eTA2007::Output},{eTA2007::ObjMesInstr}})
        ;
}

cCollecSpecArg2007 & cAppli_EcartometrySimul::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
    return    anArgOpt
           << AOpt2007(mNameRefIm,"RefIm","Reference image (measures and calibration), default=first of the list")
           << AOpt2007(mTr,"Tr","Translation of plate B between two successive images",{eTA2007::HDV})
           << AOpt2007(mW,"W","Amplitude of random rotation of plate B (rad)",{eTA2007::HDV})
           << AOpt2007(mAmplCamT,"AmplCamT","Amplitude of random translation of camera",{eTA2007::HDV})
           << AOpt2007(mAmplCamR,"AmplCamR","Amplitude of random rotation of camera (rad)",{eTA2007::HDV})
           << AOpt2007(mSigmaIm,"SigmaIm","Gaussian noise on image measures (pixel)",{eTA2007::HDV})
        ;
}

tPoseR cAppli_EcartometrySimul::InitPlate
       (
           const std::string & aDir3D,
           const std::string & aDir2D,
           bool                IsA,
           std::vector<cTarget> & aVTarget
       )
{
    cSetMesGndPt aSetMes;
    if (IsA)
    {
        mPhProj.LoadGCP3D(aSetMes);
        mPhProj.LoadIm(aSetMes,mNameRefIm);
    }
    else
    {
        mPhProj.LoadGCP3DFromFolder(aDir3D,aSetMes,nullptr);
        mPhProj.LoadImFromFolder(aDir2D,aSetMes,nullptr,mNameRefIm);
    }

    cSet2D3D aSet23;
    aSetMes.ExtractMes1Im(aSet23,mNameRefIm);
    MMVII_INTERNAL_ASSERT_User(aSet23.NbPair()>3,eTyUEr::eNotEnoughData,
                               "Image [" + mNameRefIm + "]: not enough 3D-2D pairs for space resection (4 or more needed), got " + ToStr(aSet23.NbPair()));

    aVTarget.clear();
    for (const auto & aMes : aSetMes.MesImOfPt())
    {
        if (! aMes.VMeasures().empty())
        {
            const cMes1Gnd3D & aGCP = aSetMes.MesGCP().at(aMes.NumPt());
            aVTarget.push_back({aGCP.mNamePt,aGCP.mPt});
        }
    }

    return mCalib->RansacPoseEstimSpaceResection(true,aSet23,500).IndexExtre();
}

int cAppli_EcartometrySimul::ExportPlate
    (
        const cSensorCamPC & aCam,
        const std::vector<cTarget> & aVTarget,
        const std::string & aDirOut
    )
{
    cSetMesPtOf1Im aSetOut(mNameIm);
    for (const auto & aTarget : aVTarget)
    {
        if (aCam.IsVisible(aTarget.mP3))
        {
            cPt2dr aPIm = aCam.Ground2Image(aTarget.mP3);
            if (mSigmaIm>0)
                aPIm += cPt2dr(RandNormal(0.0,mSigmaIm),RandNormal(0.0,mSigmaIm));
            if ((aPIm.x()>=0) && (aPIm.y()>=0) && (aPIm.x()<mCalib->SzPix().x()) && (aPIm.y()<mCalib->SzPix().y()))
                aSetOut.AddMeasure(cMesIm1Pt(aPIm,aTarget.mName,1.0f));
        }
    }
    aSetOut.ToFile(aDirOut + aSetOut.StdNameFile());
    return aSetOut.Measures().size();
}

int cAppli_EcartometrySimul::Exe()
{
    mPhProj.FinishInit();

    const std::vector<std::string> & aVNames = VectMainSet(0);
    MMVII_INTERNAL_ASSERT_User(!aVNames.empty(),eTyUEr::eEmptyPattern,"the pattern selects no image");
    SetIfNotInit(mNameRefIm,aVNames.at(0));
    mNameRefIm = FileOfPath(mNameRefIm,false);

    int aKRef = -1;
    for (int aK=0 ; aK<int(aVNames.size()) ; aK++)
        if (FileOfPath(aVNames.at(aK),false) == mNameRefIm)
            aKRef = aK;
    MMVII_INTERNAL_ASSERT_User(aKRef>=0,eTyUEr::eUnknownName,"reference image [" + mNameRefIm + "] is not among the selected images");

    cDirsPhProj * aDirGCP3D_B = mPhProj.NewDPIn(eTA2007::ObjCoordWorld,mDirGCP3D_B);
    cDirsPhProj * aDirMes2D_B = mPhProj.NewDPIn(eTA2007::ObjMesInstr,mDirMes2D_B);
    cDirsPhProj * aDirOut_B   = mPhProj.NewDPIn(eTA2007::ObjMesInstr,mDirOut_B);
    CreateDirectories(aDirOut_B->FullDirIn(),true);

    mCalib = mPhProj.InternalCalibFromStdName(mNameRefIm);

    // Initial state : poses (camera->plate) of the reference image, w.r.t. A and B
    std::vector<cTarget> aVTargetA;
    std::vector<cTarget> aVTargetB;
    tPoseR aPA0 = InitPlate("","",true,aVTargetA);
    tPoseR aPB0 = InitPlate(aDirGCP3D_B->FullDirIn(),aDirMes2D_B->FullDirIn(),false,aVTargetB);
    tPoseR aPAB0 = aPA0 * aPB0.MapInverse();  // pose A<-B at reference

    std::string aIdReport = "EcartometrySimul_" + mPhProj.DPOrient().DirIn();
    InitReportCSV(aIdReport,"csv",false,{"Image","K","Tx","Ty","Tz","AngleB","NbPtsA","NbPtsB"});

    for (int aKIm=0 ; aKIm<int(aVNames.size()) ; aKIm++)
    {
        mNameIm = FileOfPath(aVNames.at(aKIm),false);
        int aK = aKIm - aKRef;

        // Motion of B (in its reference frame) and perturbation of camera, none for the reference image
        tPoseR aMotionB = tPoseR::Identity();
        tPoseR aPA = aPA0;
        if (aK != 0)
        {
            tRotR aRotB = (mW>0) ? tRotR::RandomRot(mW) : tRotR::Identity();
            aMotionB = tPoseR(mTr*tREAL8(aK),aRotB);

            cPt3dr aDCam = cPt3dr::PRandInSphere() * mAmplCamT;
            tRotR  aRotCam = (mAmplCamR>0) ? tRotR::RandomRot(mAmplCamR) : tRotR::Identity();
            aPA = tPoseR(aPA0.Tr()+aDCam,aPA0.Rot()*aRotCam);
        }
        tPoseR aPB = (aPAB0 * aMotionB).MapInverse() * aPA;

        cSensorCamPC aCamA(mNameIm,aPA,mCalib);
        cSensorCamPC aCamB(mNameIm,aPB,mCalib);
        int aNbA = ExportPlate(aCamA,aVTargetA,mPhProj.DPGndPt2D().FullDirOut());
        int aNbB = ExportPlate(aCamB,aVTargetB,aDirOut_B->FullDirIn());

        cPt3dr aTr = aMotionB.Tr();
        AddOneReportCSV(aIdReport,{mNameIm,ToStr(aK),ToStr(aTr.x()),ToStr(aTr.y()),ToStr(aTr.z()),
                                   ToStr(aMotionB.Rot().Angle()),ToStr(aNbA),ToStr(aNbB)});
        StdOut() << mNameIm << " K=" << aK << " NbPtsA=" << aNbA << " NbPtsB=" << aNbB << "\n";
    }

    return EXIT_SUCCESS;
}

/* ==================================================== */

tMMVII_UnikPApli Alloc_EcartometrySimul(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
    return tMMVII_UnikPApli(new cAppli_EcartometrySimul(aVArgs,aSpec));
}

cSpecMMVII_Appli  TheSpec_EcartometrySimul
    (
        "OriEcartometrySimul",
        Alloc_EcartometrySimul,
        "Simulation of GCP image measures of two plates (B moving, A fixed), for testing OriEcartometry",
        {eApF::Ori,eApF::Simul},
        {eApDT::Ori},
        {eApDT::ObjMesInstr},
        __FILE__
    );
}; // MMVII
