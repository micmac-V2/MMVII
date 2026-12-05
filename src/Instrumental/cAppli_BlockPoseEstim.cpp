#include "MMVII_InstrumentalBlock.h"
#include "cMMVII_Appli.h"
#include "MMVII_Triangles.h"
/**
  \file cAppli_BlockPoseEstim.cpp

  \brief Pose estimation of a calibrated rigid block of cameras (stereo rig) from GCP.
  For each time stamp, the GCP seen in at least 2 images are intersected in the block frame, then
  the isometry block->world is estimated by Ransac, scored by image reprojection.
*/

namespace MMVII
{

/// One image measure of a GCP, with the camera expressed in the block frame
struct cMesReprojBlock
{
    const cSensorCamPC * mCam;    ///< camera, with its pose in the block frame
    cPt2dr               mPIm;    ///< image measure
    cPt3dr               mPWorld; ///< ground coordinates of the GCP
};

/**  Saturated reprojection score of a candidate isometry block->worlParis et Londres ont dénoncé, jeudi 3 décembre, un « faux grossier », après la publication en ligne d’un document présenté comme le compte rendu d’une discussion entre le président de la République française, Emmanuel Macron, et le premier ministre britannique, Andy Burnham, prêtant au premier le souhait que la guerre en Ukraine se prolonge « au moins jusqu’en 2029 », le temps que l’Europe se réarme.d : each GCP is moved to the block frame
     and projected in its camera, the residual (pixel) r is saturated by r*Sigma/(Sigma+r).
     If aVRes is not null, the non saturated residuals are filled. */
tREAL8 ScoreReprojIsometry
       (
            const tPoseR & aBlock2World,
            const std::vector<cMesReprojBlock> & aVMes,
            tREAL8 aSigmaPix,
            std::vector<tREAL8> * aVRes = nullptr
       )
{
    tPoseR aWorld2Block = aBlock2World.MapInverse();
    if (aVRes)
        aVRes->clear();

    tREAL8 aSum = 0.0;
    for (const auto & aMes : aVMes)
    {
        cPt3dr aPBlock = aWorld2Block.Value(aMes.mPWorld);
        tREAL8 aRes = aMes.mCam->AngularProjResiudal(cPair2D3D(aMes.mPIm,aPBlock),true);
        aSum += aRes * aSigmaPix / (aSigmaPix + aRes);
        if (aVRes)
            aVRes->push_back(aRes);
    }
    return aSum;
}

/* *************************************************************** */
/*                                                                 */
/*                    cAppli_BlockPoseEstim                        */
/*                                                                 */
/* *************************************************************** */

class cAppli_BlockPoseEstim : public cMMVII_Appli
{
     public :
        cAppli_BlockPoseEstim(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli &);
        cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override;
        cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override;
        int Exe() override;

     private :
        /// Estimate and save the poses of all images of one time stamp, false if not enough data
        bool OneTimeStamp(const cIrbComp_TimeS &);

        cPhotogrammetricProject   mPhProj;
        std::string               mSpecImIn;
        std::string               mNameBloc;
        int                       mNbTest;    ///< number of Ransac samples
        tREAL8                    mSigmaPix;  ///< saturation of reprojection residual, in pixel
        bool                      mShow;
};

cAppli_BlockPoseEstim::cAppli_BlockPoseEstim(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli & aSpec) :
    cMMVII_Appli (aVArgs,aSpec),
    mPhProj      (*this),
    mNameBloc    (cIrbCal_Block::theDefaultName),
    mNbTest      (1000),
    mSigmaPix    (2.0),
    mShow        (false)
{
}

cCollecSpecArg2007 & cAppli_BlockPoseEstim::ArgObl(cCollecSpecArg2007 & anArgObl)
{
     return anArgObl
             <<  Arg2007(mSpecImIn,"Pattern/file for images", {{eTA2007::MPatFile,"0"},{eTA2007::FileDirProj}}  )
             <<  mPhProj.DPOrient().ArgDirInMand("Input calibration")
             <<  mPhProj.DPBlockInstr().ArgDirInMand()
             <<  mPhProj.DPGndPt3D().ArgDirInMand()
             <<  mPhProj.DPGndPt2D().ArgDirInMand()
             <<  mPhProj.DPOrient().ArgDirOutMand()
     ;
}

cCollecSpecArg2007 & cAppli_BlockPoseEstim::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
     return anArgOpt
            << AOpt2007(mNameBloc,"NameBloc","Name of the block",{{eTA2007::HDV}})
            << AOpt2007(mNbTest,"NbTest","Number of samples in Ransac",{{eTA2007::HDV}})
            << AOpt2007(mSigmaPix,"SigmaPix","Saturation of reprojection residual (pixel) in Ransac score",{{eTA2007::HDV}})
            << AOpt2007(mShow,"Show","Show detail of each time stamp",{{eTA2007::HDV}})
     ;
}

bool cAppli_BlockPoseEstim::OneTimeStamp(const cIrbComp_TimeS & aDataTS)
{
    // [0]  Load measures, the cameras being in the block frame
    cSetMesGndPt aSet;
    mPhProj.LoadGCP3D(aSet);
    const std::string & aTimeS = aDataTS.Ident();
    for (const auto & aCamComp : aDataTS.SetCams().VCompPoses())
    {
        if (aCamComp.IsInit())
            mPhProj.LoadIm(aSet,aCamComp.NameIm(),nullptr,aCamComp.CamPC(),true);
    }

    // [1]  Intersect in block frame the points seen at least twice, collect all measures for the score
    std::vector<cPt3dr>  aVPBlock;
    std::vector<cPt3dr>  aVPWorld;
    std::vector<cMesReprojBlock> aVMes;
    for (const auto & aMulIm : aSet.MesImOfPt())
    {
        const cPt3dr & aPWorld = aSet.MesGCPOfNum(aMulIm.NumPt()).mPt;
        std::vector<tSeg3dr> aVSeg;
        for (size_t aKIm=0 ; aKIm<aMulIm.VMeasures().size() ; aKIm++)
        {
            const cSensorImage * aSens = aSet.VSens().at(aMulIm.VImages().at(aKIm));
            aVSeg.push_back(aSens->Image2Bundle(aMulIm.VMeasures().at(aKIm)));
            aVMes.push_back({dynamic_cast<const cSensorCamPC*>(aSens),aMulIm.VMeasures().at(aKIm),aPWorld});
        }
        if (aVSeg.size()>=2)
        {
            aVPBlock.push_back(RobustBundleInters(aVSeg));
            aVPWorld.push_back(aPWorld);
        }
    }

    if (aVPBlock.size()<3)
    {
        StdOut() << "Time stamp " << aTimeS << " : only " << aVPBlock.size() << " point(s) seen twice, skipped" << std::endl;
        return false;
    }

    // [2]  Ransac on isometry block->world, from 3 points, scored by reprojection
    std::vector<cSetIExtension> aVSub;
    GenRanQsubCardKAmongN(aVSub,mNbTest,3,aVPBlock.size());

    cWhichMin<tPoseR,tREAL8> aWMin(tPoseR::Identity(),1e60);
    bool aFoundSample = false;
    for (const auto & aSub : aVSub)
    {
        tPoseR::tTabMin aTabIn,aTabOut;
        for (int aK=0 ; aK<3 ; aK++)
        {
            aTabIn[aK]  = aVPBlock.at(aSub.mElems.at(aK));
            aTabOut[aK] = aVPWorld.at(aSub.mElems.at(aK));
        }
        // skip (almost) aligned samples, the isometry would be undefined
        if (tTri3dr(aTabOut[0],aTabOut[1],aTabOut[2]).Regularity() > 1e-3)
        {
           tPoseR aIso = tPoseR::FromMinimalSamples(aTabIn,aTabOut);
           aWMin.Add(aIso,ScoreReprojIsometry(aIso,aVMes,mSigmaPix));
           aFoundSample = true;
        }
    }
    if (!aFoundSample)
    {
        StdOut() << "Time stamp " << aTimeS << " : only aligned points, skipped" << std::endl;
        return false;
    }
    tPoseR aBlock2World = aWMin.IndexExtre();

    // [3]  Statistics
    std::vector<tREAL8> aVRes;
    ScoreReprojIsometry(aBlock2World,aVMes,mSigmaPix,&aVRes);
    size_t aNbInl = 0;
    for (const auto & aRes : aVRes)
        if (aRes < mSigmaPix)
            aNbInl++;
    StdOut() << "Time stamp " << aTimeS << " : " << aVPBlock.size() << " pts, "
             << " Med residual(pix)=" << NonConstMediane(aVRes)
             << " Inliers(<" << mSigmaPix << ")=" << aNbInl << "/" << aVMes.size() << std::endl;

    // [4]  Save the pose of all the images of the time stamp
    for (const auto & aCamComp : aDataTS.SetCams().VCompPoses())
    {
        if (aCamComp.IsInit())
        {
            cSensorCamPC * aCamBloc = aCamComp.CamPC();
            cSensorCamPC aCam(aCamComp.NameIm(),aBlock2World * aCamBloc->Pose(),aCamBloc->InternalCalib());
            mPhProj.SaveCamPC(aCam);
        }
    }
    return true;
}

int cAppli_BlockPoseEstim::Exe()
{
    mPhProj.FinishInit();

    cIrbComp_Block aCompBlock(mPhProj,mNameBloc);

    // [0]  Group the images by time stamp, the poses being those of the calibration in the block
    aCompBlock.AddImagesPoses(VectMainSet(0),true,true);

    // [1]  Estimate each time stamp
    int aNbOk = 0;
    for (const auto & aPairTS : aCompBlock.DataTS())
    {
        if (OneTimeStamp(aPairTS.second))
            aNbOk++;
    }
    StdOut() << "Time stamps estimated : " << aNbOk << "/" << aCompBlock.DataTS().size() << std::endl;

    auto aSysCoGCP = mPhProj.CurSysCoGCP(SVP::Yes,IO::In);
    if (aSysCoGCP)
        mPhProj.SaveCurSysCoOri(aSysCoGCP);

    return aNbOk>0 ? EXIT_SUCCESS : EXIT_FAILURE;
}

/* ==================================================== */

tMMVII_UnikPApli Alloc_BlockPoseEstim(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
    return tMMVII_UnikPApli(new cAppli_BlockPoseEstim(aVArgs,aSpec));
}

cSpecMMVII_Appli  TheSpec_BlockPoseEstim
    (
        "OriPoseEstimBlockRig",
        Alloc_BlockPoseEstim,
        "Pose estimation of a calibrated rigid block of cameras from GCP (isometry by Ransac)",
        {eApF::Ori},
        {eApDT::Orient,eApDT::ObjCoordWorld,eApDT::ObjMesInstr,eApDT::BlockInstr},
        {eApDT::Orient},
        __FILE__
    );

}; // MMVII
