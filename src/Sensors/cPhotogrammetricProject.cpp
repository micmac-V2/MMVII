#include "MMVII_PCSens.h"
#include "MMVII_DeclareCste.h"
#include "MMVII_Sys.h"
#include "MMVII_Radiom.h"
#include "MMVII_2Include_Serial_Tpl.h"
#include "MMVII_BlocRig.h"
#include "MMVII_DeclareCste.h"
#include "MMVII_Clino.h"
#include "cExternalSensor.h"
#include "MMVII_Topo.h"
#include "MMVII_PoseRel.h"
#include "MMVII_InstrumentalBlock.h"
#include "MMVII_DeclareAllCmd.h"

/**
   \file  cPhotogrammetricProject.cpp

   \brief file for handling names/upload/download of photogram data (pose,calib, ...)

   test Git
*/


namespace MMVII
{
/** "Facility" class for function like "LoadMeasureImFromFolder" where we want to change temporarilly
 * the input directory of cDirsPhProj, use the destructor to automatically restor initial context */
class cAutoChgRestoreDefFolder
{
public :
    cAutoChgRestoreDefFolder(const std::string & aFolder,const cDirsPhProj & aDP, bool aIsIn);
    ~cAutoChgRestoreDefFolder();
private :
    cDirsPhProj & mDP;
    bool mIsIn;
    std::string   mCurDir; // if empty: nothing to restore, dir was not init beforehand
};

cAutoChgRestoreDefFolder::cAutoChgRestoreDefFolder(const std::string & aFolder,const cDirsPhProj & aDP, bool aIsIn) :
    mDP          (const_cast<cDirsPhProj&> (aDP)),
    mIsIn        (aIsIn),
    mCurDir      (mIsIn? (mDP.DirInIsInit()?mDP.DirIn():""):(mDP.DirOutIsInit()?mDP.DirOut():""))
{
    if (mIsIn)
        mDP.SetDirIn(aFolder);
    else
        mDP.SetDirOut(aFolder);
}
cAutoChgRestoreDefFolder::~cAutoChgRestoreDefFolder()
{
    if (!mCurDir.empty())
    {
        if (mIsIn)
            mDP.SetDirIn(mCurDir);
        else
            mDP.SetDirOut(mCurDir);
    }
}

    // =============================================================================

std::string SuppressDirFromNameFile(const std::string & aDir,const std::string & aName,bool ByDir)
{
    // mOriIn.starts_with(aDir);  -> C++20
    // to see if StringDirSeparator() is not a meta carac on window ?

     std::string aPat =  "(.*" + aDir+")?" + "([A-Za-z0-9_.-]+)";
     if (ByDir)
         aPat = aPat + "[\\/]?";
     else
         aPat = aPat + "\\." +  GlobTaggedNameDefSerial()  ;
     if (! MatchRegex(aName,aPat))
     {
         MMVII_UserError
         (
             eTyUEr::eUnClassedError,
             "SuppressDirFromNameFile:No match for subdir, with name=" + aName + " Dir=" + aDir
         );
     }
     std::string aRes =  ReplacePattern(aPat,"$2",aName);

     return aRes;
}

   /* ********************************************************** */
   /*                                                            */
   /*                       cDirsPhProj                          */
   /*                                                            */
   /* ********************************************************** */

        //   ======================  creation =======================================

cDirsPhProj::cDirsPhProj(eTA2007 aMode,cPhotogrammetricProject & aPhp):
   mMode           (aMode),
   mPhp            (aPhp),
   mAppli          (mPhp.Appli()),
   mPrefix         (E2Str(mMode)),
   mDirLocOfMode   (MMVII_DirPhp + mPrefix + StringDirSeparator()),
   mPurgeOut       (false),
   mAllowDirInEmpty  (false)
{
     aPhp.AddDirProj(this);
}

std::string cDirsPhProj::StdDirOfType(eTA2007 aType,const std::string & aPrefix)
{
   return      MMVII_DirPhp
             + E2Str(aType) +  StringDirSeparator()
             + aPrefix +   StringDirSeparator()
    ;

}

std::string cDirsPhProj::DefNameArgOpt(eTA2007 aMode,bool isIn)
{
   return  std::string(isIn ? "In" : "Out") + E2Str(aMode);
}

void cDirsPhProj::SetAllowDirInEmpty()
{
    mAllowDirInEmpty = true;
}

const std::string &  cDirsPhProj::DirLocOfMode() const { return mDirLocOfMode; }

std::string cDirsPhProj::ComputeFullDir(const std::string& aDirIn) const
{
   return    mAppli.DirProject() + mDirLocOfMode + aDirIn + StringDirSeparator();
}

void cDirsPhProj::Finish()
{
    //  Allow user to specify indiferrently short name of full name, will extract short name
    // for ex :   "MMVII-PhgrProj/Orient/Test/" ,  "Test/",  "Test" ...  =>   "Test"
    //
    if (mAppli.IsInit(&mDirIn))  // dont do it if mDirIn not used ...
        mDirIn  = SuppressDirFromNameFile(mDirLocOfMode,mDirIn,true);

   // mFullDirIn  = mAppli.DirProject() + mDirLocOfMode + mDirIn + StringDirSeparator();
    mFullDirIn =  ComputeFullDir(mDirIn);

    //  MPD, new check, seems correct, hope it will not create new bug ... , New modif,
    //  we accept this case with NONE, because for "historical" reason, this is the convention
    //  used by OriBundleAdj, when we do pure topo (i.e. w/o camera, poses ...)
    if (mAppli.IsInSpec(&mDirIn) && IsInit(&mDirIn) &&  (mDirIn != MMVII_NONE) && (!mAllowDirInEmpty))
    {
        if (! IsDirectory(mFullDirIn) )
        {
            MMVII_UserError(eTyUEr::eDirInDoesntExist,"for dir in : "+mDirIn + " Type=" + E2Str(mMode));
//            StdOut()  << " mFullDirIn "  << mFullDirIn  << " " << IsDirectory(mFullDirIn) << "\n";
        }
    }

    // To see if this rule applies always, 4 now dont see inconvenient
    if (mAppli.IsInSpec(&mDirOut) &&  (! mAppli.IsInit(&mDirOut)))
    {
       mDirOut = mDirIn;
    }

    if (mAppli.IsInit(&mDirOut))  // dont do it if mDirIn not used ...
        mDirOut  = SuppressDirFromNameFile(mDirLocOfMode,mDirOut,true);
    mFullDirOut = mAppli.DirProject() + mDirLocOfMode + mDirOut + StringDirSeparator();

    // Create output directory if needed
    if ( ((mAppli.IsInSpec(&mDirOut)) || (mAppli.IsInit(&mDirOut)))  && (mDirOut!=MMVII_NONE))
    {
        CreateDirectories(mFullDirOut);
        if (mPurgeOut)
           RemoveRecurs(mFullDirOut,true);
    }
}

        //   ======================  Arg for command =======================================

tPtrArg2007    cDirsPhProj::ArgDirInMand(const std::string & aMesg,std::string * aDest)
{
    return  Arg2007 ((aDest ? *aDest : mDirIn) ,StrWDef(aMesg,"Input " +mPrefix) ,{mMode,eTA2007::Input });
}
tPtrArg2007    cDirsPhProj::ArgDirInMand(const std::string & aMesg)
{
        return ArgDirInMand(aMesg,nullptr);
}

tPtrArg2007    cDirsPhProj::ArgDirInOpt
               (
                      const std::string & aNameVar,
                      const std::string & aMsg,
                      const  std::vector<tSemA2007> & aOptAdd
                )
{
    std::vector<tSemA2007>   aVOpt{mMode,eTA2007::Input};
    AppendIn(aVOpt,aOptAdd);
    //if (WithHDV) aVOpt.push_back(eTA2007::HDV);
    return  AOpt2007
            (
               mDirIn,
               StrWDef(aNameVar,"In"+mPrefix) ,
               StrWDef(aMsg,"Input "  + mPrefix),
               aVOpt
            );
}


tPtrArg2007    cDirsPhProj::ArgDirInputOptWithDef
              (
                    const std::string & aDef,
                    const std::string & aNameVar,
                    const std::string & aMsg,
                    const  std::vector<tSemA2007> & aOptAdd
               )
{

    mDirIn = aDef;
    mAppli.SetVarInit(&mDirIn);
    return ArgDirInOpt(aNameVar,aMsg,Append({eTA2007::HDV},aOptAdd));
}





tPtrArg2007    cDirsPhProj::ArgDirOutMand(const std::string & aMesg)
{
     return  Arg2007(mDirOut,StrWDef(aMesg,"Output " + mPrefix),{mMode,eTA2007::Output});
}

tPtrArg2007    cDirsPhProj::ArgDirOutOpt(const std::string & aNameVar,const std::string & aMsg,bool WithDV)
{
    std::vector<tSemA2007>   aVOpt{mMode,eTA2007::Output};
    if (WithDV) aVOpt.push_back(eTA2007::HDV);
    return  AOpt2007
            (
                mDirOut,
                StrWDef(aNameVar,"Out"+mPrefix),
                StrWDef(aMsg,"Output " + mPrefix),
                aVOpt
            );
}

tPtrArg2007    cDirsPhProj::ArgDirOutOptWithDef(const std::string & aDef,const std::string & aNameVar,const std::string & aMsg)
{
    mDirOut = aDef;
    // Because it creates false log cmd
    if (Nb_GenArgsSpec_Running()==0)
    {
        mAppli.SetVarInit(&mDirOut);
    }
    return ArgDirOutOpt(aNameVar,aMsg,true);
}

bool cDirsPhProj::CheckDirExists(bool In, bool DoError) const
{
    std::string aPath = In?mFullDirIn:mFullDirOut;
    bool aExists = IsDirectory(aPath);
    if (DoError)
    {
        MMVII_INTERNAL_ASSERT_User(aExists, eTyUEr::eOpenFile, aPath+" is not a directory!");
    }
    return aExists;
}


        //   ======================  Initialization =======================================

void cDirsPhProj::AssertDirInIsInit()    const
{
     MMVII_INTERNAL_ASSERT_User(mAppli.IsInit(&mDirIn),eTyUEr::eUnClassedError,"Input-Dir " + mPrefix  +" required non init");
}
void cDirsPhProj::AssertDirOutIsInit()    const
{
     MMVII_INTERNAL_ASSERT_User(mAppli.IsInit(&mDirOut),eTyUEr::eUnClassedError,"Output-Dir " + mPrefix  +" required non init");
}

bool cDirsPhProj::DirInIsInit() const
{
    return (mDirIn!= MMVII_NONE)  && mAppli.IsInit(&mDirIn);
}
bool cDirsPhProj::DirInIsNONE() const
{
    return  mAppli.IsInit(&mDirIn) && (mDirIn== MMVII_NONE);
}



bool cDirsPhProj::DirOutIsInit() const
{
    return (mDirOut!= MMVII_NONE) && mAppli.IsInit(&mDirOut);
}

bool  cDirsPhProj::DirIsInit(bool isIn) const
{
    return  isIn ? DirInIsInit() : DirOutIsInit();
}

        //   ======================  Accessor/Modifier =======================================

const std::string & cDirsPhProj::DirIn() const
{
   AssertDirInIsInit();
   return mDirIn;
}
const std::string & cDirsPhProj::DirOut() const
{
   AssertDirOutIsInit();
   return mDirOut;
}
eTA2007 cDirsPhProj::Mode() const {return mMode;}

const std::string & cDirsPhProj::FullDirIn() const
{
   AssertDirInIsInit();
   return mFullDirIn;
}

const std::string & cDirsPhProj::FullDirOut() const
{
   AssertDirOutIsInit();
   return mFullDirOut;
}

const std::string & cDirsPhProj::FullDirInOut(bool isIn) const
{
   return isIn ? FullDirIn() : FullDirOut();
}

const std::string & cDirsPhProj::DirInOut(bool isIn) const
{
   return isIn ? DirIn() : DirOut();
}


void cDirsPhProj::SetDirIn(const std::string & aDirIn)
{
     mDirIn = aDirIn;
     mAppli.SetVarInit(&mDirIn); // required becaus of AssertOriInIsInit
    //  StdOut() << "cDirsPhProj::SetDirI In cDirsPhProj::SetDirIn\n";
    // MPD : may be dangerous, but seems required, dont understand why it was not made before
    Finish();
}

void cDirsPhProj::SetFullDirIn(const std::string & aFullDirIn)
{
    // In case we want to load oris from another directory
     mFullDirIn = aFullDirIn;
}

void cDirsPhProj::SetDirInIfNoInit(const std::string & aDirIn)
{
    if (! DirInIsInit())
       SetDirIn(aDirIn);
}

void cDirsPhProj::SetDirOut(const std::string & aDirOut)
{
     mDirOut = aDirOut;
     mAppli.SetVarInit(&mDirOut); // required becaus of AssertOriInIsInit
     Finish();
}

void cDirsPhProj::SetDirOutInIfNotInit()
{
    //StdOut() << "cDirsPhProj::SetDirOutInIfNotInilll=" << __LINE__ << "\n";
    if (! DirOutIsInit())
    {
        SetDirOut(DirIn());
    }
   // StdOut() << "cDirsPhProj::SetDirOutInIfNotInilll=" << __LINE__ << "\n";

}


   /* ********************************************************** */
   /*                                                            */
   /*                 cPhotogrammetricProject                    */
   /*                                                            */
   /* ********************************************************** */

        //  =============  Construction & destuction =================

cPhotogrammetricProject::cPhotogrammetricProject(cMMVII_Appli & anAppli) :
    mAppli            (anAppli),
    mCurSysCo         (nullptr),
    mChSysCo          (),
    mDPOrient         (eTA2007::Orient,*this),
    mDPOriTriplets    (eTA2007::OriTriplet,*this),
    mDPRadiomData     (eTA2007::RadiomData,*this),
    mDPRadiomModel    (eTA2007::RadiomModel,*this),
    mDPMeshDev        (eTA2007::MeshDev,*this),
    mDPMask           (eTA2007::Mask,*this),
    mDPGndPt3D        (eTA2007::ObjCoordWorld,*this),
    mDPGndPt2D        (eTA2007::ObjMesInstr,*this),
    mDPTieP           (eTA2007::TieP,*this),
    mDPMulTieP        (eTA2007::MulTieP,*this),
    mDPSiftKey        (eTA2007::SiftKey,*this),
    mDPMetaData       (eTA2007::MetaData,*this),
    mDPBlockInstr     (eTA2007::InstrBlock,*this),
//    mDPRigBloc        (eTA2007::RigBlock,*this),  // RIGIDBLOC
//    mDPClinoMeters    (eTA2007::Clino,*this),
    mDPMeasuresClino  (eTA2007::MeasureClino,*this),
    mDPTopoMes        (eTA2007::Topo,*this),  // Topo
    mDPTLS    (eTA2007::TLS,*this),  // TLS
    mDPOriRel         (eTA2007::OriRel,*this),
    mGlobCalcMTD      (nullptr)
{
}


void cPhotogrammetricProject::FinishInit()
{

    mFolderProject = mAppli.DirProject() ;

    mDirPhp   = mFolderProject + MMVII_DirPhp + StringDirSeparator();
    mDirVisu  = mDirPhp + "VISU" + StringDirSeparator();
    mDirVisuAppliInit  = mDirVisu + mAppli.Specs().Name()  + StringDirSeparator();
    mDirVisuAppliFinal = mDirVisuAppliInit;
    mDirTLSRasters = mDirPhp + "TLSRasters" + StringDirSeparator();
    mDirSysCo = mDirPhp + E2Str(eTA2007::SysCo) + StringDirSeparator();
    mDirImportInitOri =  mDirPhp + "InitialOrientations" + StringDirSeparator();

    mDirSimul = mDirPhp + "SIMUL" + StringDirSeparator();
    mDirSimulAppli = mDirSimul +  mAppli.Specs().Name()  + StringDirSeparator();

    if (mAppli.LevelCall()==0)
    {
        CreateDirectories(mDirVisu);
        CreateDirectories(mDirVisuAppliInit);
        CreateDirectories(mDirSysCo);
        CreateDirectories(mDirImportInitOri);
        CreateDirectories(mDirTLSRasters);
        CreateDirectories(mDirSimul);
        CreateDirectories(mDirSimulAppli);
    }


    mDPOrient.Finish();
    mDPOriTriplets.Finish();
    mDPRadiomData.Finish();
    mDPRadiomModel.Finish();
    mDPMeshDev.Finish();
    mDPMask.Finish();
    mDPGndPt3D.Finish();
    mDPGndPt2D.Finish();
    mDPTieP.Finish();
    mDPMulTieP.Finish();
    mDPSiftKey.Finish();
    mDPMetaData.Finish();
    mDPBlockInstr.Finish() ;
    //mDPRigBloc.Finish() ; // RIGIDBLOC
    // mDPClinoMeters.Finish() ;
    mDPMeasuresClino.Finish() ;
    mDPTopoMes.Finish() ; // TOPO
    mDPTLS.Finish() ;
    mDPOriRel.Finish() ;


    // One more modif, it has side effect to articially  make mDPMetaData an Output, so we create "by hand" the folder
    // std::string aDirMTD = mDirPhp + E2Str(eTA2007::MetaData) + StringDirSeparator() + "Std" + StringDirSeparator() ;
    std::string aDirMTD = mDPMetaData.ComputeFullDir("Std");
    CreateDirectories(aDirMTD);
    /*
    StdOut()  << "DITRMTD "<< aDirMTD << "\n";
    // Force the creation of directory for metadata spec, make
    if (! mDPMetaData.DirOutIsInit())
    {
        mDPMetaData.ArgDirOutOptWithDef("Std","","");
    }
    */
    //  Make Std as default value for input
    if (! mDPMetaData.DirInIsInit())
        mDPMetaData.SetDirIn("Std");

    mDPMetaData.Finish();
    // Create an example file  if none exist
    GenerateSampleCalcMTD();

    // read the data base of existing cameras
    MakeCamDataBase();

    if (mAppli.IsInit(&mNameChSysCo))
    {
       mChSysCo = ChangSysCo(mNameChSysCo);
    }

    if (mAppli.IsInit(&mNameCurSysCo))
    {
       mCurSysCo = ReadSysCo(mNameCurSysCo);
    }


}

void cPhotogrammetricProject::AddDirProj(const cDirsPhProj* aDP)
{
    mAllDir.push_back(aDP);
}


cDirsPhProj * cPhotogrammetricProject::NewDPIn(eTA2007 aType,const std::string & aDirIn)
{
    cDirsPhProj * aDP = new cDirsPhProj(aType,*this);
    aDP->SetDirIn(aDirIn);
    aDP->Finish();
    mDirAdded.push_back(aDP);

    return aDP;
}


cPhotogrammetricProject::~cPhotogrammetricProject()
{
   // StdOut() << "XXX~cPhotogrammetricProject " << mAppli.Specs().Name() << "\n";
    if (Nb_GenArgsSpec_Running()==0) // mAppli.Specs().Name() == TheSpecGenArgsSpec.Name())
    {
        for (const auto &  aDirP : mAllDir)
        {
            if (aDirP->DirOutIsInit() && (mAppli.LevelCall()==0))
            {

                std::string aNameFileLog = aDirP->FullDirOut() + "MMVII-LogCmdModif.txt";

                cMMVII_Ofs  aOfs(aNameFileLog,eFileModeOut::AppendText);

                aOfs.Ofs() << "=============================================================\n\n";
                aOfs.Ofs() <<   mAppli.CommandOfMain().Com() << " \n";
               // aOfs.Ofs() << "MODEEEE= " <<  E2Str(aDirP->Mode()) << "\n";
                aOfs.Ofs() << "  ending correctly at : " <<  mAppli.StrDateCur() << "\n\n";

            }
        }
    }

    DeleteMTD();
    DeleteAllAndClear(mDirAdded);
}


cMMVII_Appli &  cPhotogrammetricProject::Appli()    {return mAppli;}

const std::string & cPhotogrammetricProject::TaggedNameDefSerial() const {return mAppli.TaggedNameDefSerial();}
const std::string & cPhotogrammetricProject::VectNameDefSerial() const {return mAppli.VectNameDefSerial();}

cDirsPhProj &   cPhotogrammetricProject::DPOrient() {return mDPOrient;}
cDirsPhProj &   cPhotogrammetricProject::DPOriTriplets() {return mDPOriTriplets;}
cDirsPhProj &   cPhotogrammetricProject::DPRadiomData() {return mDPRadiomData;}
cDirsPhProj &   cPhotogrammetricProject::DPRadiomModel() {return mDPRadiomModel;}
cDirsPhProj &   cPhotogrammetricProject::DPMeshDev() {return mDPMeshDev;}
cDirsPhProj &   cPhotogrammetricProject::DPMask() {return mDPMask;}
cDirsPhProj &   cPhotogrammetricProject::DPGndPt3D() {return mDPGndPt3D;}
cDirsPhProj &   cPhotogrammetricProject::DPGndPt2D() {return mDPGndPt2D;}
cDirsPhProj &   cPhotogrammetricProject::DPMetaData() {return mDPMetaData;}
cDirsPhProj &   cPhotogrammetricProject::DPTieP() {return mDPTieP;}
cDirsPhProj &   cPhotogrammetricProject::DPMulTieP() {return mDPMulTieP;}
cDirsPhProj &   cPhotogrammetricProject::DPSiftKey() {return mDPSiftKey;}
cDirsPhProj &   cPhotogrammetricProject::DPBlockInstr() {return mDPBlockInstr;}
//cDirsPhProj &   cPhotogrammetricProject::DPRigBloc() {return mDPRigBloc;} // RIGIDBLOC
//cDirsPhProj &   cPhotogrammetricProject::DPClinoMeters() {return mDPClinoMeters;}
cDirsPhProj &   cPhotogrammetricProject::DPMeasuresClino() {return mDPMeasuresClino;}
cDirsPhProj &   cPhotogrammetricProject::DPTopoMes() {return mDPTopoMes;} // TOPO
cDirsPhProj &   cPhotogrammetricProject::DPTLS() {return mDPTLS;}
cDirsPhProj &   cPhotogrammetricProject::DPOriRel() {return mDPOriRel;}


const cDirsPhProj &   cPhotogrammetricProject::DPOrient() const {return mDPOrient;}
const cDirsPhProj &   cPhotogrammetricProject::DPOriTriplets() const {return mDPOriTriplets;}
const cDirsPhProj &   cPhotogrammetricProject::DPRadiomData() const {return mDPRadiomData;}
const cDirsPhProj &   cPhotogrammetricProject::DPRadiomModel() const {return mDPRadiomModel;}
const cDirsPhProj &   cPhotogrammetricProject::DPMeshDev() const {return mDPMeshDev;}
const cDirsPhProj &   cPhotogrammetricProject::DPMask() const {return mDPMask;}
const cDirsPhProj &   cPhotogrammetricProject::DPGndPt3D() const {return mDPGndPt3D;}
const cDirsPhProj &   cPhotogrammetricProject::DPGndPt2D() const {return mDPGndPt2D;}
const cDirsPhProj &   cPhotogrammetricProject::DPMetaData() const {return mDPMetaData;}
const cDirsPhProj &   cPhotogrammetricProject::DPTieP() const {return mDPTieP;}
const cDirsPhProj &   cPhotogrammetricProject::DPMulTieP() const {return mDPMulTieP;}
const cDirsPhProj &   cPhotogrammetricProject::DPSiftKey() const {return mDPSiftKey;}
const cDirsPhProj &   cPhotogrammetricProject::DPBlockInstr() const {return mDPBlockInstr;}
//const cDirsPhProj &   cPhotogrammetricProject::DPRigBloc() const {return mDPRigBloc;} // RIGIDBLOC
//const cDirsPhProj &   cPhotogrammetricProject::DPClinoMeters() const {return mDPClinoMeters;} // RIGIDBLOC
const cDirsPhProj &   cPhotogrammetricProject::DPMeasuresClino() const {return mDPMeasuresClino;} // RIGIDBLOC
const cDirsPhProj &   cPhotogrammetricProject::DPTopoMes() const {return mDPTopoMes;} // Topo


const std::string &   cPhotogrammetricProject::DirPhp() const   {return mDirPhp;}
const std::string &   cPhotogrammetricProject::DirVisu() const  {return mDirVisu;}
const std::string &   cPhotogrammetricProject::DirVisuAppli() const  {return mDirVisuAppliFinal;}
const std::string &   cPhotogrammetricProject::DirTLSRasters() const  {return mDirTLSRasters;}

const std::string &   cPhotogrammetricProject::DirSimul() const  {return mDirSimul;}
const std::string &   cPhotogrammetricProject::DirSimulAppli() const  {return mDirSimulAppli;}

void cPhotogrammetricProject::SetVisuSubDir(const std::string & aDir)
{
    mDirVisuAppliFinal = mDirVisuAppliInit + aDir + StringDirSeparator();
    CreateDirectories(mDirVisuAppliFinal);
}

const cDirsPhProj &   cPhotogrammetricProject::DPOriRel() const {return mDPOriRel;}


std::vector<const cDirsPhProj *> cPhotogrammetricProject::AllDpTieP() const
{
    return {&DPTieP(),&DPMulTieP(),&DPGndPt2D()};
}

bool cPhotogrammetricProject::AtLeastOneTiePModeIsInit() const
{
   for (const auto & aDP : AllDpTieP())
       if (aDP->DirInIsInit())
           return true;
   return false;
}

void cPhotogrammetricProject::AssertAtLeastOneTiePModeIsInit() const
{
    MMVII_INTERNAL_ASSERT_User(AtLeastOneTiePModeIsInit(),eTyUEr::eNoTiePOrEquiv,"None of possible tie points source was init");
}



std::vector< cDirsPhProj *> cPhotogrammetricProject::AllDpTieP()
{
    return {&DPTieP(),&DPMulTieP(),&DPGndPt2D()};
}

cCollecSpecArg2007 & cPhotogrammetricProject::AddAllDpTieP( cCollecSpecArg2007 & aCol)
{
    for (const auto & aPtrDP : AllDpTieP())
        aCol << aPtrDP->ArgDirInOpt();
    return aCol;
}



        //  =============  Radiometric Data =================

cImageRadiomData * cPhotogrammetricProject::ReadRadiomData(const std::string & aNameIm) const
{
    mDPRadiomData.AssertDirInIsInit();

    std::string aFullName  = mDPRadiomData.FullDirIn() + cImageRadiomData::NameFileOfImage(aNameIm);
    return cImageRadiomData::FromFile(aFullName);
}

void cPhotogrammetricProject::SaveRadiomData(const cImageRadiomData & anIRD) const
{
    anIRD.ToFile(mDPRadiomData.FullDirOut()+anIRD.NameFile());
}

        //  =============  Radiometric Calibration =================

cCalibRadiomIma * cPhotogrammetricProject::ReadCalibRadiomIma(const std::string & aNameIm) const
{
/* With only the name of images and the folder, cannot determinate the model used, so the methods
 * test the possible model by testing existence of files.
 */
    std::string aNameFile = mDPRadiomModel.FullDirIn() + PrefixCalRadRad + aNameIm + "." + TaggedNameDefSerial();
    if (ExistFile(aNameFile))
       return cCalRadIm_Pol::FromFile(aNameFile);

   MMVII_UserError(eTyUEr::eUnClassedError,"Cannot determine Image RadiomCalib  for :" + aNameIm + " in " + mDPRadiomModel.DirIn());
   return nullptr;
}

void cPhotogrammetricProject::SaveCalibRad(const cCalibRadiomIma & aCalRad) const
{
     aCalRad.ToFile(mDPRadiomModel.FullDirOut() + PrefixCalRadRad + aCalRad.NameIm()+ "." + TaggedNameDefSerial());
}

std::string cPhotogrammetricProject::NameCalibRadiomSensor(const cPerspCamIntrCalib & aCam,const cMetaDataImage & aMTD) const
{
    return  PrefixCalRadRad  + "Sensor-" + aCam.Name() + "-Aperture_" + ToStr(aMTD.Aperture());
}

std::string cPhotogrammetricProject::NameCalibRSOfImage(const std::string & aNameIm) const
{
     cMetaDataImage aMetaData =  GetMetaData(aNameIm);
     cPerspCamIntrCalib* aCalib = InternalCalibFromImage(aNameIm);

     return NameCalibRadiomSensor(*aCalib,aMetaData);
}

cRadialCRS * cPhotogrammetricProject::CreateNewRadialCRS(size_t aDegree,const std::string& aNameIm,bool WithCste,int aDegPol)
{
      thread_local static std::map<std::string,cRadialCRS *> TheDico;
      std::string aNameCal = NameCalibRSOfImage(aNameIm);

      cRadialCRS * &  aRes = TheDico[aNameCal];

      if (aRes != nullptr)  return aRes;

      cPerspCamIntrCalib* aCalib = InternalCalibFromImage(aNameIm);

      aRes = new cRadialCRS(aCalib->PP(),aDegree,aCalib->SzPix(),aNameCal,WithCste,aDegPol);

      mAppli.AddObj2DelAtEnd(aRes);

      return aRes;
}


        //  ============================================
        //                   Orientation
        //  ============================================

const std::string &   cPhotogrammetricProject::DirImportInitOri() const { return mDirImportInitOri; }


bool cPhotogrammetricProject::IsOriInDirInit() const
{
    return mDPOrient.DirInIsInit();
}

         //  =============  Central Perspective camera =======================

void cPhotogrammetricProject::SaveCamPC(const cSensorCamPC & aCamPC) const
{
    // aCamPC.ToFile(mDPOrient.FullDirOut() + aCamPC.NameOriStd());
    SaveSensor(aCamPC);
}

void cPhotogrammetricProject::SaveSensorIntermediate(const cSensorImage & aSens, int aNumIter) const
{
    std::string aOriOutDir = mDPOrient.FullDirOut();
    aOriOutDir = aOriOutDir.substr(0,aOriOutDir.size()-1);
    cAutoChgRestoreDefFolder  aCRDF(aOriOutDir+"_"+ToStr(aNumIter,4),DPOrient(), false);
    SaveSensor(aSens);
}

void cPhotogrammetricProject::SaveSensor(const cSensorImage & aSens) const
{
     if ( mDPOrient.DirOut() == MMVII_NONE)
        return;


    /*  Supression by global pattern can be very slow with big data
     *  So we creat the first time a map that contain for an image all the files corresponding to
     *  a sensor in the standard out folder.
     *
     *  This is done by (1) computing all the file (2) use regular expression to recover the
     *  name of image from the file.  This works because the MMVII prefix dont contain any "-" .
     */
    thread_local static std::map<std::string,std::vector<std::string>> TheMapIm2Sensors;
    thread_local static bool First = true;
    if (First)
    {
         First = false;
         std::string aPat2Sup =  "Ori-[A-Za-z0-9]*-(.*)." + GlobTaggedNameDefSerial()  ;
         std::string aFullPat2Sup = mDPOrient.FullDirOut() + aPat2Sup;
         tNameSet aSet = SetNameFromPat(aFullPat2Sup);

         std::vector<std::string> aVect = ToVect(aSet);
         for (const auto & aNameSens : aVect)
         {
            std::string aNameIm = PatternKthSubExpr(aPat2Sup,1,aNameSens);

            TheMapIm2Sensors[aNameIm].push_back(aNameSens);
         }
    }


    // We dont want to have different variant of the same image in a given folder
    // so supress potentiel existing orientation of the same image
    // CM: Should be ...Image() + "\\." + Glob..., but '\' is a directory separator on Windows
    //     and SplitDirAndFile() called by RemovePatternFile() will do bad things in this case ...
    //
    //

    if (0)
    {
        //     can be very slow with big data file  ...
        std::string aPat2Sup = mDPOrient.FullDirOut() + "Ori-.*-" + aSens.NameImage() + "." + GlobTaggedNameDefSerial()  ;
        RemovePatternFile(aPat2Sup,false);
    }
    else
    {
         for (const  auto & aName : TheMapIm2Sensors[aSens.NameImage()])
         {
             RemoveFile(mDPOrient.FullDirOut() + aName);
         }
    }

    aSens.ToFile(mDPOrient.FullDirOut() + aSens.NameOriStd());

    // if (UserIsMPD())
    {
        if (aSens.HasCoordinateSystem())
        {
            SaveCurSysCoOri(ReadSysCo(aSens.GetCoordinateSystem()));
        }
    }
}



void cPhotogrammetricProject::SaveCalibPC(const  cPerspCamIntrCalib & aCalib) const
{
    std::string aNameCalib = mDPOrient.FullDirOut() + aCalib.Name() + "." + TaggedNameDefSerial();
    aCalib.ToFileIfFirstime(aNameCalib);
}


cSensorCamPC * cPhotogrammetricProject::ReadCamPC(const cDirsPhProj & aDP,const std::string & aNameIm,bool ToDeleteAutom,bool SVP) const
{
    aDP.AssertDirInIsInit();

    std::string aNameCam  =  aDP.FullDirIn() + cSensorCamPC::NameOri_From_Image(aNameIm);

    // if kindly asked and dont exist return
    if ( SVP && (!ExistFile(aNameCam)) )
    {
       return nullptr;
    }
    // Modif MPD : if we want to delete it ourself (ToDeleteAuto=false) it must not be a remanent object
    // cSensorCamPC * aCamPC =  cSensorCamPC::FromFile(aNameCam,!ToDelete);
    cSensorCamPC * aCamPC =  cSensorCamPC::FromFile(aNameCam,ToDeleteAutom);

    if (ToDeleteAutom)
       cMMVII_Appli::AddObj2DelAtEnd(aCamPC);


    return aCamPC;
}

cSensorCamPC * cPhotogrammetricProject::ReadCamPC(const std::string & aNameIm,bool ToDeleteAutom,bool SVP) const
{
    return ReadCamPC(mDPOrient,aNameIm,ToDeleteAutom,SVP);
}

tPoseR cPhotogrammetricProject::ReadPoseCamPC(const std::string & aNameIm,bool * IsOk) const
{
    cSensorCamPC * aCamPC = ReadCamPC(aNameIm,DelAuto::Yes,SVP::Yes);

    if (IsOk)
    {
       *IsOk = aCamPC!=nullptr;
       if (!*IsOk)
          return tPoseR::RandomIsom3D(10);
     }
    else
    {
        MMVII_INTERNAL_ASSERT_strong(aCamPC!=nullptr,"Cannot ReadPoseCamPC");
    }

    return aCamPC->Pose();
}

cSensorCamPC * cPhotogrammetricProject::ReadCamPCFromFolder
               (
                      const std::string& aFolder,
                      const std::string & aNameIm,
                      bool ToDeleteAutom,
                      bool SVP
               ) const
{
    cAutoChgRestoreDefFolder  aCRDF(aFolder,DPOrient(),true); // Chg Folder and restore at destruction
    return  ReadCamPC(aNameIm,ToDeleteAutom,SVP);
}

cSensorImage* cPhotogrammetricProject::ReadSensor(const std::string  &aNameIm,bool ToDeleteAutom,bool SVP) const
{
     cSensorImage*   aSI;
     cSensorCamPC *  aSPC;

     ReadSensor(aNameIm,aSI,aSPC,ToDeleteAutom,SVP);

     return aSI;
}

void cPhotogrammetricProject::ReadSensor(const std::string  &aNameIm,cSensorImage* & aSI,cSensorCamPC * & aSPC,bool ToDeleteAutom,bool SVP) const
{
     aSI = nullptr;
     aSPC =nullptr;

     // Try a stenope camera which has interesting properties
     aSPC = ReadCamPC(aNameIm,ToDeleteAutom,true);
     // Try TLS
     if (aSPC==nullptr) aSPC = ReadTLS(aNameIm,ToDeleteAutom,true);

     if (aSPC !=nullptr)
     {
        aSI = aSPC;
        return;
     }


     // Else try an external sensor
     if (aSI==nullptr) aSI =  SensorTryReadImported(*this,aNameIm);
     if (aSI==nullptr) aSI =  SensorTryReasChSys(*this,aNameIm);
     if (aSI==nullptr) aSI =  SensorTryReadSensM2D(*this,aNameIm);

     if (aSI!=nullptr)
     {
        if (ToDeleteAutom)
           cMMVII_Appli::AddObj2DelAtEnd(aSI);

        return;
     }


     if (!SVP)
     {
         std::string aErrorMessage = "Cannot get sensor for image " + aNameIm;
         if (mDPOrient.DirInIsInit())
         {
             aErrorMessage += " in Ori " + mDPOrient.DirIn();
         }
         MMVII_UserError
         (
             eTyUEr::eUnClassedError,
             aErrorMessage
         );
     }
}

cSensorImage* cPhotogrammetricProject::ReadSensorFromFolder(const std::string  & aFolder,const std::string  &aNameIm,bool ToDeleteAutom,bool SVP) const
{
     cAutoChgRestoreDefFolder  aCRDF(aFolder,DPOrient(),true); // Chg Folder and restore at destruction
     cSensorImage* aSensor = ReadSensor(aNameIm,true/*ToDelAutom*/);
     return aSensor;
}


cPerspCamIntrCalib *  cPhotogrammetricProject::InternalCalibFromImage(const std::string & aNameIm) const
{
    //  alloc sensor and if exist, extract internal, destroy
    //  else try to extract calib from standard name
    //    * case where nor calib nor pose exist, and must be created from xif still to implemant
    mDPOrient.AssertDirInIsInit();

    // Modif MPD because, for still unexplained reason, the above version bugs if we create first the
    // internal calib, then the CamPC (as if object was both destroyed & remanent, obviously
    // not a good idea...)
   // return InternalCalibFromStdName(aNameIm);


    // Re modif MPD, because previous version do not work when calib is include in Orient
    // and there is no meta-data for computing from name. So to avoir first problem,
    // we make sensor PC a auto delete cam (seconde true param), and do not delete it.
    // Hope, it's OK now ..
    cSensorCamPC *  aPC = ReadCamPC(aNameIm,true,SVP::Yes);
    if (aPC==nullptr)
    {
        return InternalCalibFromStdName(aNameIm);
    }

    cPerspCamIntrCalib * aCalib = aPC->InternalCalib();
    // delete aPC;

    return aCalib;

}
        //  =============  Calibration =================

std::string  cPhotogrammetricProject::StdNameCalibOfImage(const std::string aNameIm) const
{
     cMetaDataImage aMTD = GetMetaData(mFolderProject+FileOfPath(aNameIm,false));
// StdOut() << "StdNameCalibOfImageStdNameCalibOfImage " <<  aMTD.InternalCalibGeomIdent()  << "\n";
     return aMTD.InternalCalibGeomIdent();
}

std::string  cPhotogrammetricProject::FullDirCalibIn() const
{
   mDPOrient.AssertDirInIsInit();
   return mDPOrient.FullDirIn();
}
std::string  cPhotogrammetricProject::FullDirCalibOut() const
{
   return mDPOrient.FullDirOut();
}

cPerspCamIntrCalib *   cPhotogrammetricProject::InternalCalibFromStdNameCalib
                       (
                             const std::string aLocalNameCalib,
                             bool isRemanent
                       ) const
{
    if (mDPOrient.DirInIsNONE())
       return nullptr;

    std::string aFullNameCalib = FullDirCalibIn() + aLocalNameCalib + "." + TaggedNameDefSerial();
    cPerspCamIntrCalib * aCalib = cPerspCamIntrCalib::FromFile(aFullNameCalib,isRemanent);

    return aCalib;
}

cPerspCamIntrCalib *   cPhotogrammetricProject::InternalCalibFromStdName(const std::string aNameIm,bool isRemanent) const
{
    return InternalCalibFromStdNameCalib(StdNameCalibOfImage(aNameIm),isRemanent);
}

cPerspCamIntrCalib *  cPhotogrammetricProject::InternalCalibFromFolderStdName
                      (
                           const std::string & aNameFolder,
                           const std::string aNameIm,
                           bool isRemanent
                      ) const
{
    cAutoChgRestoreDefFolder  aCRDF(aNameFolder,DPOrient(),true);
    return InternalCalibFromStdName(aNameIm,isRemanent);
}
//cAutoChgRestoreDefFolder  aCRDF(aFolder,DPOrient(),true); // Chg Folder and restore at destruction


        //  =============  Masks =================

std::string cPhotogrammetricProject::NameMaskOfImage(const std::string & aNameImage) const
{
    return mDPMask.FullDirIn() + aNameImage + ".tif";
}

bool  cPhotogrammetricProject::ImageHasMask(const std::string & aNameImage) const
{
   return    mDPMask.DirInIsInit()
          && ExistFile(NameMaskOfImage(aNameImage)) ;
}

cIm2D<tU_INT1>  cPhotogrammetricProject::MaskWithDef(const std::string & aNameImage,const cBox2di & aBox,bool DefVal,bool OkNoMasq) const
{
    if (ImageHasMask( aNameImage))
    {
        return cIm2D<tU_INT1>::FromFile(NameMaskOfImage(aNameImage),aBox);
    }

     MMVII_INTERNAL_ASSERT_always(OkNoMasq,"Masq dont exist for image : " + aNameImage);

    return cIm2D<tU_INT1> (aBox.Sz(),nullptr,  (DefVal ? eModeInitImage::eMIA_V1 : eModeInitImage::eMIA_Null)) ;
}

cIm2D<tU_INT1>  cPhotogrammetricProject::MaskOfImage(const std::string & aNameImage,const cBox2di & aBox) const
{
        return MaskWithDef(aNameImage,aBox,false,false);
}

        //  =============  PointsMeasures =================

void cPhotogrammetricProject::SaveMeasureIm(const cSetMesPtOf1Im &  aSetM) const
{
     aSetM.ToFile(mDPGndPt2D.FullDirOut() +aSetM.StdNameFile());
}

std::string cPhotogrammetricProject::NameMeasureGCPIm(const std::string & aNameIm,bool isIn) const
{
    return  mDPGndPt2D.FullDirInOut(isIn) + cSetMesPtOf1Im::StdNameFileOfIm(FileOfPath(aNameIm,false)) ;
}


bool cPhotogrammetricProject::HasMeasureIm(const std::string & aNameIm,bool InDir) const
{
   return ExistFile(NameMeasureGCPIm(aNameIm,InDir));
}

bool cPhotogrammetricProject::HasMeasureImFolder(const std::string & aFolder,const std::string & aNameIm) const
{
     cAutoChgRestoreDefFolder  aCRDF(aFolder,DPGndPt2D(), true); // Chg Folder and restore at destruction
     return HasMeasureIm(aNameIm,true);
}


cSetMesPtOf1Im cPhotogrammetricProject::LoadMeasureIm(const std::string & aNameIm,bool isIn,bool SVP) const
{
   //  std::string aDir = mDPPointsMeasures.FullDirInOut(isIn);
   //  return cSetMesPtOf1Im::FromFile(aDir+cSetMesPtOf1Im::StdNameFileOfIm(aNameIm));

   std::string aName = NameMeasureGCPIm(aNameIm,isIn);
   if (SVP && (!ExistFile(aName)))
       return cSetMesPtOf1Im();

   return cSetMesPtOf1Im::FromFile(aName);
}

cSetMesPtOf1Im* cPhotogrammetricProject::RemanentLoadMeasureIm(const std::string & aNameIm) const
{
    return SimpleRemanentNewObjectFromFile<cSetMesPtOf1Im>(NameMeasureGCPIm(aNameIm,true));
}

void cPhotogrammetricProject::SaveGCP3D(const cSetMesGnd3D & aMGCP3D, const std::string &aDefaultOutName, bool aDoAddCurSysCo, cMMVII_BundleAdj *aBA) const
{
    std::map<std::string, MMVII::cSetMesGnd3D> aSplittedGCP3D = aMGCP3D.SplitPerOutDir(aDefaultOutName);
    for (auto& [aDirName, aSetMesGnd3D] : aSplittedGCP3D)
    {
        if (!aDirName.empty()) // outname="" means do not export
        {
            bool aDoExportSigmas = false;
            if ((aSetMesGnd3D.Measures().size()>0)
                &&(aSetMesGnd3D.Measures()[0].mMesDirInfo))
                    aDoExportSigmas = aSetMesGnd3D.Measures()[0].mMesDirInfo->mDoExportSigmas;

            if (aDoExportSigmas) // update all points sigmas
            {
                MMVII_INTERNAL_ASSERT_User(aBA, eTyUEr::eUnClassedError, "SaveGCP3D tries to exports sigmas but no BA given");
                for (auto & aMesGnd : aSetMesGnd3D.Measures())
                    aMesGnd.SetSigma2(aBA->GetGCP_UC_UK(aMesGnd.mNamePt));
            }

            cAutoChgRestoreDefFolder  aCRDF(aDirName,DPGndPt3D(),false); // Chg output Folder and restore at destruction
            aSetMesGnd3D.ToFile(mDPGndPt3D.FullDirOut() + aMGCP3D.StdNameFile());
            if (aDoAddCurSysCo)
                SaveCurSysCoGCP(CurSysCo(DPGndPt3D(),true));
        }
    }
}

std::string cPhotogrammetricProject::GCPPattern(const std::string & aArgPatFiltr) const
{
    return (aArgPatFiltr=="") ? (cSetMesGnd3D::ThePrefixFiles + ".*." +TaggedNameDefSerial())  : aArgPatFiltr;
}

std::vector<std::string>  cPhotogrammetricProject::ListFileGCP(const std::string & aArgPatFiltr) const
{
   std::string aPatFiltr = GCPPattern(aArgPatFiltr);
   std::string aDir = mDPGndPt3D.FullDirIn();
   std::vector<std::string> aRes;

   GetFilesFromDir(aRes,aDir,AllocRegex(aPatFiltr));

   for (auto & aName : aRes)
      aName = aDir + aName;

   return aRes;
}

void cPhotogrammetricProject::LoadGCP3D(cSetMesGndPt& aSetMes,cMes3DDirInfo * aMesDirInfo, const std::string & aArgPatFiltr,const std::string & aFiltrNameGCP,
                                      const std::string & aFiltrAdditionalInfoGCP) const
{
    if (mDPGndPt3D.DirIn()==MMVII_NONE) // allow no input
        return;

   std::vector<std::string> aListFileGCP = ListFileGCP(aArgPatFiltr);
   MMVII_INTERNAL_ASSERT_User(!aListFileGCP.empty(),eTyUEr::eUnClassedError,"No file found in LoadGCP");

   for (const auto  & aNameFile : aListFileGCP)
   {
       cSetMesGnd3D aMesGCP3D = cSetMesGnd3D::FromFile(aNameFile);
       if ( (!aFiltrNameGCP.empty()) || (!aFiltrAdditionalInfoGCP.empty()) )
          aMesGCP3D = aMesGCP3D.Filter(aFiltrNameGCP, aFiltrAdditionalInfoGCP);

       aSetMes.AddMes3D(aMesGCP3D, aMesDirInfo);

   }
}


cSetMesGnd3D cPhotogrammetricProject::LoadGCP3D() const
{
    cSetMesGndPt  aSetMesIm;
    LoadGCP3D(aSetMesIm);
    return aSetMesIm.AllMesGCP();
}

cSetMesGnd3D cPhotogrammetricProject::LoadGCP3DFromFolder(const std::string & aFolder) const
{
     cAutoChgRestoreDefFolder  aCRDF(aFolder,DPGndPt3D(),true); // Chg Folder and restore at destruction
     return  LoadGCP3D();
}



cSetMesPtOf1Im cPhotogrammetricProject::LoadMeasureImFromFolder(const std::string & aFolder,const std::string & aNameIm) const
{
     cAutoChgRestoreDefFolder  aCRDF(aFolder,DPGndPt2D(),true); // Chg Folder and restore at destruction
     return  LoadMeasureIm(aNameIm);

     // auto aRes  = LoadMeasureIm(aNameIm);
     // FakeUseIt(
     // return aRes;
     /*
     cDirsPhProj& aDPPM = const_cast<cPhotogrammetricProject *>(this)->DPPointsMeasures();
     // Save current orientation and fix new
     std::string aDirInit = aDPPM.DirIn();
     aDPPM.SetDirIn(aFolder);

     cSetMesPtOf1Im aRes = LoadMeasureIm(aNameIm);
     // Restore initial current orientation
     aDPPM.SetDirIn(aDirInit);

     return aRes;
     */

}


void cPhotogrammetricProject::LoadGCP3DFromFolder
     (const std::string & aFolder,
          cSetMesGndPt& aSetMes,
          MMVII::cMes3DDirInfo *aMesDirInfo,
          const std::string & aArgPatFiltr,
          const std::string & aFiltrNameGCP,
          const std::string & aFiltrAdditionalInfoGCP) const
{
     cAutoChgRestoreDefFolder  aCRDF(aFolder,DPGndPt3D(), true); // Chg Folder and restore at destruction
     LoadGCP3D(aSetMes,aMesDirInfo,aArgPatFiltr,aFiltrNameGCP,aFiltrAdditionalInfoGCP);
}

void cPhotogrammetricProject::CpGCPPattern(const std::string & aDirIn,const std::string & aDirOut,const std::string & aArgPatFiltr) const
{
   CopyPatternFile(aDirIn,GCPPattern(aArgPatFiltr),aDirOut);
   CopyPatternFile(aDirIn,"CurSysCo.xml",aDirOut);
}

void cPhotogrammetricProject::CpGCP() const
{
        CpGCPPattern(mDPGndPt3D.FullDirIn(),mDPGndPt3D.FullDirOut());
}

void cPhotogrammetricProject::CpMeasureIm() const
{
    CopyPatternFile
    (
        mDPGndPt2D.FullDirIn(),
        cSetMesPtOf1Im::ThePrefixFiles+ ".*"+ TaggedNameDefSerial(),
        mDPGndPt2D.FullDirOut()
    );
}




void cPhotogrammetricProject::LoadIm(cSetMesGndPt& aSetMes, const std::string & aNameIm, MMVII::cMes2DDirInfo *aMesDirInfo, cSensorImage * aSIm, bool SVP) const
{
//    std::string aDir = mDPPointsMeasures.FullDirIn();
   //cSetMesPtOf1Im  aSetIm = cSetMesPtOf1Im::FromFile(aDir+cSetMesPtOf1Im::StdNameFileOfIm(aNameIm));
   if (SVP && (! ExistFile(NameMeasureGCPIm(aNameIm,true))))
   {
      // StdOut() << "LoadImLoadIm " << aNameIm << "\n";
      return;
   }
      //  StdOut() << "LoadImLoadIm " << aNameIm << "\n";
   cSetMesPtOf1Im  aSetIm = LoadMeasureIm(aNameIm, true, SVP);
   aSetMes.AddMes2D(aSetIm,aSIm,aMesDirInfo);
}

void cPhotogrammetricProject::LoadImFromFolder
     (
           const std::string & aFolder,
           cSetMesGndPt& aSetMes,
           cMes2DDirInfo * aMesDirInfo,
           const std::string & aNameIm,
           cSensorImage * aSIm,bool SVP
     ) const
{
    cAutoChgRestoreDefFolder  aCRDF(aFolder,DPGndPt2D(), true); // Chg Folder and restore at destruction
    DPGndPt2D().CheckDirExists(true, true);
    LoadIm(aSetMes,aNameIm,aMesDirInfo,aSIm,SVP);
}

cSet2D3D  cPhotogrammetricProject::LoadSet32(const std::string & aNameIm) const
{
    cSetMesGndPt aSetMes;

    LoadGCP3D(aSetMes);
    LoadIm(aSetMes,aNameIm);

    cSet2D3D aSet23;
    aSetMes.ExtractMes1Im(aSet23,aNameIm);

    return aSet23;
}


void cPhotogrammetricProject::SaveAndFilterAttrEll(const cSetMesPtOf1Im &  aSetM,const std::list<std::string> & ToRem) const
{

     std::string  aNameIn = cSaveExtrEllipe::NameFile(*this,aSetM,true);
     if (!ExistFile(aNameIn))
        return;

     std::vector<cSaveExtrEllipe> aVSEEIn;
     ReadFromFile(aVSEEIn,aNameIn);

     std::vector<cSaveExtrEllipe> aVSEEOut;
     for (const auto & aSEE : aVSEEIn)
         if (! BoolFind(ToRem,aSEE.mNameCode))
            aVSEEOut.push_back(aSEE);
     SaveInFile(aVSEEOut,cSaveExtrEllipe::NameFile(*this,aSetM,false));
}
     // ============================   LINES ==============================================

std::string  cPhotogrammetricProject::NameFileLines(const std::string & aNameIm,bool isIn) const
{
    return DPGndPt2D().FullDirInOut(isIn) + "SegsAntiParal-"+ aNameIm + "."+ GlobTaggedNameDefSerial();
}

bool   cPhotogrammetricProject::HasFileLines(const std::string & aNameIm)  const
{
    return ExistFile(NameFileLines(aNameIm,IO::In));
}

bool   cPhotogrammetricProject::HasFileLinesFolder(const std::string & aFolder,const std::string & aNameIm)  const
{
    cAutoChgRestoreDefFolder  aCRDF(aFolder,DPGndPt2D(),true); // Chg Folder and restore at destruction
    return HasFileLines(aNameIm);
}




void  cPhotogrammetricProject::SaveLines(const cLinesAntiParal1Im &aLAP1I) const
{
    SaveInFile(aLAP1I,NameFileLines(aLAP1I.mNameIm,IO::Out));
}

cLinesAntiParal1Im  cPhotogrammetricProject::ReadLines(const std::string & aNameIm) const
{
    cLinesAntiParal1Im aRes;
    ReadFromFile(aRes,NameFileLines(aNameIm,IO::In));
    return aRes;
}

cLinesAntiParal1Im  cPhotogrammetricProject::ReadLinesFolder(const std::string & aFolder,const std::string & aNameIm) const
{
    cAutoChgRestoreDefFolder  aCRDF(aFolder,DPGndPt2D(),true); // Chg Folder and restore at destruction
    return ReadLines(aNameIm);
}

        //  =============  Multiple Tie Points =================

std::string cPhotogrammetricProject::NameMultipleTieP(const std::string & aNameIm) const
{
   return "PMUL-"+ aNameIm + "." + VectNameDefSerial();
}

        //  =============  SIFT key points =================

static const std::string TheSiftKeyPrefix = "SIFT-";
static const std::string TheSiftKeyPostfix = ".key";

std::string cPhotogrammetricProject::NameCmdFile(const cDirsPhProj & aDP,bool IsIn,const std::string & aNameIm) const
{
    return aDP.FullDirInOut(IsIn)+ "Cmd-" + aNameIm + "." + TaggedNameDefSerial();
}

std::string cPhotogrammetricProject::NameCmdKeySift(bool IsIn,const std::string & aNameIm) const
{
    return NameCmdFile(mDPSiftKey,IsIn,aNameIm);
}

std::string cPhotogrammetricProject::NameSiftKey(const std::string & aNameIm)
{
   return TheSiftKeyPrefix + aNameIm + TheSiftKeyPostfix;
}

std::string cPhotogrammetricProject::NameSiftKeyOut(const std::string & aNameIm) const
{
   return mDPSiftKey.FullDirOut() + NameSiftKey(aNameIm);
}

std::string cPhotogrammetricProject::NameSiftKeyIn(const std::string & aNameIm) const
{
   return mDPSiftKey.FullDirIn() + NameSiftKey(aNameIm);
}

std::vector<std::string> cPhotogrammetricProject::NamesImWithSiftKeyIn() const
{
   std::vector<std::string> aRes;
   for (const auto & aNameFile : GetFilesFromDir(mDPSiftKey.FullDirIn(),AllocRegex(".*")))
   {
       if (    (aNameFile.size() > TheSiftKeyPrefix.size() + TheSiftKeyPostfix.size())
            && (aNameFile.compare(0,TheSiftKeyPrefix.size(),TheSiftKeyPrefix) == 0)
            && (aNameFile.compare(aNameFile.size()-TheSiftKeyPostfix.size(),TheSiftKeyPostfix.size(),TheSiftKeyPostfix) == 0)
          )
       {
          aRes.push_back(aNameFile.substr(TheSiftKeyPrefix.size(),aNameFile.size()-TheSiftKeyPrefix.size()-TheSiftKeyPostfix.size()));
       }
   }
   std::sort(aRes.begin(),aRes.end());
   return aRes;
}

void  cPhotogrammetricProject::SaveMultipleTieP(const cVecTiePMul& aVPm,const std::string & aNameIm) const
{
   PushPrecTxtSerial(3);
   SaveInFile(aVPm.mVecTPM,mDPMulTieP.FullDirOut()+NameMultipleTieP(aNameIm));
   PopPrecTxtSerial();
}

void  cPhotogrammetricProject::ReadMultipleTieP(cVecTiePMul& aVPm,const std::string & aNameIm,bool SVP) const
{
   std::string aNameFile = mDPMulTieP.FullDirIn()+NameMultipleTieP(aNameIm);

   if (! ExistFile(aNameFile))
   {
     MMVII_INTERNAL_ASSERT_User(SVP,eTyUEr::eUnClassedError,"Cannot find Multi Tie Points for " + aNameIm);
   }
   else
       ReadFromFile(aVPm.mVecTPM,aNameFile);

   aVPm.SortId(true);
//       ReadFromFile(aVPm.mVecTPM,mDPMulTieP.FullDirIn()+NameMultipleTieP(aNameIm));

   if (0)
   {
      StdOut() << " MTPREAD="<< aNameFile << " EXIST=" <<  ExistFile(aNameFile) <<  " NB=" << aVPm.mVecTPM.size() << "\n";
      for (int aK=0 ; aK<10 ; aK++)
          StdOut() << "   PTM=" <<  aVPm.mVecTPM.at(aK).mPt << " " <<  aVPm.mVecTPM.at(aK).mId << "\n";
   }

   aVPm.mNameIm = aNameIm;
}

void  cPhotogrammetricProject::ReadMultipleTiePFromFolder(const std::string &  aFolder,cVecTiePMul& aVPm,const std::string & aNameIm,bool SVP) const
{
     cAutoChgRestoreDefFolder  aCRDF(aFolder,DPMulTieP(),true); // Chg Folder and restore at destruction
     ReadMultipleTieP(aVPm,aNameIm,SVP);
}

std::string  cPhotogrammetricProject::MulTiePDirIn() const
{
    return DPMulTieP().DirIn();
}


cComputeMergeMulTieP * cPhotogrammetricProject::AllocStdFromMTP(const std::vector<std::string> &aVNames,
                            bool  WithIndexPt,eTriBool  WithSensor,bool  WithIndexImages
                      )
{
    return MMVII::AllocStdFromMTP(aVNames,*this,WithIndexPt,WithSensor,WithIndexImages);
}


cComputeMergeMulTieP * cPhotogrammetricProject::AllocStdFromMTPFromFolder
                       (
                            const std::string& aFolder,const std::vector<std::string> &aVNames,
                            bool  WithIndexPt,eTriBool  WithSensor,bool  WithIndexImages
                      )
{
    return MMVII::AllocStdFromMTPFromFolder(aFolder,aVNames,*this,WithIndexPt,WithSensor,WithIndexImages);
}


bool cPhotogrammetricProject::HasNbMinMultiTiePoints(const std::string & aNameIm,size_t aNbMinTieP,bool AcceptNoDirIn ) const
{
    if (!DPMulTieP().DirInIsInit())
    {
        MMVII_INTERNAL_ASSERT_strong(AcceptNoDirIn,"No DirInIsInit in HasNbMinMultiTiePoints");
        return true;
    }

    cVecTiePMul aVPM(aNameIm);
    ReadMultipleTieP(aVPM,aNameIm,true);
    return aVPM.mVecTPM.size() >= aNbMinTieP;
}



std::string cPhotogrammetricProject::NameConfigMTP(const std::string &  anExt)
{
    return  "MTP-Config." + anExt;
}

std::string cPhotogrammetricProject::NameConfigMTPIn() const
{
    return mDPMulTieP.FullDirIn() + NameConfigMTP();
}

std::string cPhotogrammetricProject::NameConfigMTPOut(const std::string &  anExt) const
{
    return mDPMulTieP.FullDirOut() + NameConfigMTP(anExt);
}



        //  =============  Homologous point =================

void  cPhotogrammetricProject::SaveHomol
      (
           const cSetHomogCpleIm & aSetHCI,
           const std::string & aNameIm1 ,
           const std::string & aNameIm2,
           const std::string & aDirIn
      ) const
{
        std::string aDir = (aDirIn=="") ? mDPTieP.FullDirOut() : aDirIn;

        aDir = aDir + aNameIm1 + StringDirSeparator();
        CreateDirectories(aDir);

        std::string  aName = aDir+aNameIm2 + "." +  VectNameDefSerial();
        aSetHCI.ToFile(aName);
}

std::string cPhotogrammetricProject::NameTiePIn(const std::string & aNameIm1,const std::string & aNameIm2,const std::string & aDirIn) const
{
    std::string aDir = (aDirIn=="") ? mDPTieP.FullDirIn() : mDPTieP.ComputeFullDir(aDirIn);
    return  aDir+aNameIm1+StringDirSeparator()+aNameIm2+"."+VectNameDefSerial();
}

std::vector<t2S> cPhotogrammetricProject::ReadPairImageHavingTiep(const std::string & aDirIn) const
{
    const std::string aDir = (aDirIn=="") ? mDPTieP.FullDirIn() : mDPTieP.ComputeFullDir(aDirIn);
    const std::string aPostfix = "." + VectNameDefSerial();

    // Layout is the one of SaveHomol : "Dir/Im1/Im2.ext"
    std::vector<t2S> aRes;
    for (const auto & aIm1 : GetSubDirFromDir(aDir,AllocRegex(".*")))
    {
        for (const auto & aFile : GetFilesFromDir(aDir+aIm1+StringDirSeparator(),AllocRegex(".*")))
        {
            if (    (aFile.size() > aPostfix.size())
                 && (aFile.compare(aFile.size()-aPostfix.size(),aPostfix.size(),aPostfix) == 0)
               )
            {
                const std::string aIm2 = aFile.substr(0,aFile.size()-aPostfix.size());
                // By construction a pair is stored only once, with Im1<Im2
                MMVII_INTERNAL_ASSERT_strong(aIm1<aIm2,"TieP pair not ordered : " + aIm1 + " " + aIm2 + " in " + aDir);
                aRes.emplace_back(aIm1,aIm2);
            }
        }
    }
    std::sort(aRes.begin(),aRes.end());
    return aRes;
}

std::vector<std::string> cPhotogrammetricProject::ReadImagesHavingTiep(const std::string & aDirIn) const
{
    std::set<std::string> aSetIm;
    for (const auto & [aIm1,aIm2] : ReadPairImageHavingTiep(aDirIn))
    {
        aSetIm.insert(aIm1);
        aSetIm.insert(aIm2);
    }
    return std::vector<std::string>(aSetIm.begin(),aSetIm.end());
}


void  cPhotogrammetricProject::ReadHomol
      (
           cSetHomogCpleIm & aSetHCI,
           bool  SVP,
           const std::string & aNameIm1 ,
           const std::string & aNameIm2,
           const std::string & aDirIn
      ) const
{
    std::string aName = NameTiePIn(aNameIm1,aNameIm2,aDirIn);
    if (SVP && (!ExistFile(aName)))
    {
         aSetHCI = cSetHomogCpleIm();
         return;
    }
    ReadFromFile(aSetHCI.SetH(),aName);
}

bool cPhotogrammetricProject::GenReadHomol
     (
            cSetHomogCpleIm &aSetHCI,
            std::string  aNameIm1 ,
            std::string  aNameIm2,
            const std::string & aDirIn
        ) const
{
    std::string aName = NameTiePIn(aNameIm1,aNameIm2,aDirIn);
    if (!ExistFile(aName))
    {
        aName  = NameTiePIn(aNameIm2,aNameIm1,aDirIn);
        if (ExistFile(aName))
        {
              ReadFromFile(aSetHCI.SetH(),aName);
              aSetHCI.Swap();
              return true;
        }
        return false;
    }
    ReadFromFile(aSetHCI.SetH(),aName);
    return true;
}


void  cPhotogrammetricProject::ReadHomol
      (
           cSetHomogCpleIm & aSetHCI,
           const std::string & aNameIm1 ,
           const std::string & aNameIm2,
           const std::string & aDirIn
      ) const
{
    ReadHomol(aSetHCI,false,aNameIm1,aNameIm2,aDirIn);
}

void cPhotogrammetricProject::ReadHomolMultiSrce
     (
        int & aNbInit,
        cSetHomogCpleIm &aCpleH,
        const std::string & aNI1,
        const std::string & aNI2
      ) const
{
   aNbInit=0;
   aCpleH.Clear();

    if (DPTieP().DirInIsInit())   // Case  standar tie point
    {
        aNbInit++;
       ReadHomol(aCpleH,true,aNI1,aNI2,"");
    }
    if (DPGndPt2D().DirInIsInit()) //case code target/ GCP , converted as tie points
    {
        aNbInit++;
        /*
        cSetMesPtOf1Im  aSetM1 = LoadMeasureIm(aNI1,true,true);
        cSetMesPtOf1Im  aSetM2 = LoadMeasureIm(aNI2,true,true);
        aCpleH.AddPairSet(aSetM1,aSetM2);
        */
        // In OriPoseSelecAllPAir , can be called many time, and xml read suspected to be long
        cSetMesPtOf1Im * aSetM1 = RemanentLoadMeasureIm(aNI1);
        cSetMesPtOf1Im * aSetM2 = RemanentLoadMeasureIm(aNI2);
        if (aSetM1 && aSetM2)
            aCpleH.AddPairSet(*aSetM1,*aSetM2);

    }
    if (DPMulTieP().DirInIsInit()) // Case Mutliple Tie Point converted as tie points
    {
        aNbInit++;
        cVecTiePMul aV1,aV2;
        ReadMultipleTieP(aV1,aNI1,true);
        ReadMultipleTieP(aV2,aNI2,true);
        aCpleH.AddTiePMul(aV1,aV2);
    }
}


            //  ================  Measures clino ===================

static const  std::string TheNameDefMeasureClino = "ClinoMeasures";
std::string cPhotogrammetricProject::NameFileMeasuresClino(bool Input,const std::string & aN0) const
{
     std::string  aNameFile = (aN0=="") ? (TheNameDefMeasureClino + "." +   GlobTaggedNameDefSerial() ) : aN0;

     return mDPMeasuresClino.FullDirInOut(Input) + aNameFile;
}

void cPhotogrammetricProject::SaveMeasureClino(const cSetMeasureClino & aSetM) const
{
     SaveInFile(const_cast<cSetMeasureClino&>(aSetM),NameFileMeasuresClino(false));
}

void cPhotogrammetricProject::ReadMeasureClino(cSetMeasureClino & aSet,const std::string * aPat) const
{
   ReadFromFile(aSet,NameFileMeasuresClino(true));
   if (aPat!=nullptr)
   {
      aSet.FilterByPatIdent(*aPat);
   }
}

cSetMeasureClino  cPhotogrammetricProject::ReadMeasureClino(const std::string * aPat) const
{
    cSetMeasureClino aRes;
    ReadMeasureClino(aRes,aPat);

    return aRes;
}





        //  =============  Rigid bloc  =================


                           // RIGIDBLOC
static const std::string PrefixRigidBloc = "RigidBloc_";

#if (MAINTAIN_OLD_BLOCK)

void   cPhotogrammetricProject::SaveBlocCamera(const cBlocOfCamera & aBloc) const
{
     std::string  aName = mDPRigBloc.FullDirOut()   + PrefixRigidBloc + aBloc.Name() + "." + TaggedNameDefSerial();
     aBloc.ToFile(aName);
}

                           // RIGIDBLOC
std::list<cBlocOfCamera *> cPhotogrammetricProject::ReadBlocCams() const
{
    std::list<cBlocOfCamera *> aRes;

    std::vector<std::string>  aVNames =   GetFilesFromDir(mDPRigBloc.FullDirIn(),AllocRegex(PrefixRigidBloc+".*"));
    for (const auto & aName : aVNames)
        aRes.push_back(cBlocOfCamera::FromFile(mDPRigBloc.FullDirIn()+aName));

    return aRes;
}

cBlocOfCamera * cPhotogrammetricProject::ReadUnikBlocCam() const
{
    std::list<cBlocOfCamera *>   aListBloc = ReadBlocCams();
    MMVII_INTERNAL_ASSERT_tiny(aListBloc.size()==1,"Number of bloc ="+ ToStr(aListBloc.size()));
    return *(aListBloc.begin());
}
#endif

//  =============  TLS  =================

cTLS * cPhotogrammetricProject::ReadTLS(const cDirsPhProj & aDP,const std::string &aScanName, bool ToDeleteAutom, bool SVP) const
{
    aDP.AssertDirInIsInit();
    std::string aOriName = cTLS::NameFromId(aScanName, true);
    if (aOriName == MMVII_NONE)
        return nullptr;
    std::string aScanFileName  =  aDP.FullDirIn() + aOriName;

    cTLS * aScan = nullptr;
    aScan = cTLS::FromFile(aScanFileName, DirTLSRasters(), SVP);

    if (ToDeleteAutom)
       cMMVII_Appli::AddObj2DelAtEnd(aScan);
    return aScan;
}

cTLS * cPhotogrammetricProject::ReadTLS(const std::string &aScanName, bool ToDeleteAutom, bool SVP) const
{
    return ReadTLS(mDPOrient,aScanName,ToDeleteAutom,SVP);
}

//  =============  Topo Mes  =================

void   cPhotogrammetricProject::SaveTopoMes(const cBA_Topo & aBATopo) const
{
    std::string  aName = mDPTopoMes.FullDirOut() + "TopoOut." + TaggedNameDefSerial();
    aBATopo.ToFile(aName);
}

std::vector<std::string> cPhotogrammetricProject::ReadTopoMes() const
{
    return GetFilesFromDir(mDPTopoMes.FullDirIn(),AllocRegex(std::string(".*")));
}


        //  =============  Meta Data =================

//  see cMetaDataImages.cpp

std::vector<cDataSolOriTriplet> cPhotogrammetricProject::ReadAllTriplets(const std::vector<std::string>& aVImages,bool OkEmpty,bool isIn)
    const
{
    std::vector<cDataSolOriTriplet> aRes;
    for (const auto& aNameIm : aVImages)
    {
        std::string aFileName = OriRel_OrientAllTripletsOf1Image(aNameIm,isIn);
        if (!ExistFile(aFileName))
            continue;

        std::vector<cDataSolOriTriplet> aVData;
        ReadFromFile(aVData,aFileName);
        aRes.insert(aRes.end(),aVData.begin(),aVData.end());
    }
    if (aRes.empty() && (!OkEmpty))
    {
        MMVII_UserError(eTyUEr::eUnExpectedEmptyData,"Empty set of triplet");
    }
    return aRes;
}

        // ==============  OriRel =========================


std::string cPhotogrammetricProject::OriRel_DirOfImage(const std::string& aNameIm,bool isIn) const
{
    std::string aNameDir =  DPOriRel().FullDirInOut(isIn) + LastPrefix(aNameIm) + StringDirSeparator();

    if (! isIn)
       CreateDirectories(aNameDir);

    return aNameDir;
}

void SetDefPost(std::string & aPost)
{
  if (aPost=="")
     aPost = GlobTaggedNameDefSerial();
}

std::string cPhotogrammetricProject::OriRel_NameOriAllPairsOf1Image
            (
                  const std::string& aNameIm,
                  bool isIn ,
                  std::string aPost
             ) const
{
    SetDefPost(aPost);

    return OriRel_DirOfImage(aNameIm,isIn) + std::string("OriRel_AllPairsOfIm")  + "." + aPost;
}

std::string cPhotogrammetricProject::OriRel_NameAllTripletsOf1Image
            (
                const std::string&aNameIm,
                bool isIn,
                std::string aPost
             ) const
{
    SetDefPost(aPost);

    return OriRel_DirOfImage(aNameIm,isIn) + std::string("Names_AllTripletsOfIm")  + "." + aPost;
}

std::string cPhotogrammetricProject::OriRel_OrientAllTripletsOf1Image
            (
                const std::string&aNameIm,
                bool isIn,
                std::string aPost
             ) const
{
    SetDefPost(aPost);

    return OriRel_DirOfImage(aNameIm,isIn) + std::string("Orient_AllTripletsOfIm")  + "." + aPost;
}



std::string cPhotogrammetricProject::OriRel_NameAllImages(bool isIn, std::string aPost) const
{
    SetDefPost(aPost);

    return DPOriRel().FullDirInOut(isIn)  + std::string("Names_AllImages") + "." + aPost;
}


std::string cPhotogrammetricProject::OriRel_NamePairsOfAllImages(bool isIn, std::string aPost) const
{
    SetDefPost(aPost);

    return DPOriRel().FullDirInOut(isIn)  + std::string("Names_AllPairs") + "." + aPost;
}


std::string cPhotogrammetricProject::OriRel_NameOriPair2Images
            (
                const std::string&aNameIm1,
                const std::string&aNameIm2,
                bool isIn,
                std::string aPost
             ) const
{
    SetDefPost(aPost);

   return  OriRel_DirOfImage(aNameIm1,isIn) + "OriRel_Pair" + aNameIm2 + "." + aPost;
}

std::string cPhotogrammetricProject::OriRel_NameVirtualTieP
            (
                const std::string&aNameIm1,
                bool isIn
             ) const
{
   return  OriRel_DirOfImage(aNameIm1,isIn) + "VirtualTiePoints." + PostF_DumpFiles;
}

std::string cPhotogrammetricProject::OriRel_NameSelecTripletsOf1Image(const std::string& aNameIm1,bool isIn) const
{
    return  OriRel_DirOfImage(aNameIm1,isIn) + "SelecTriplets." + PostF_DumpFiles;
}

        //  =============  Instrument bloc =================

static const std::string  PREFIX_RIG_BL = "FileRB_";

std::string   cPhotogrammetricProject::NameRigBoI(const std::string & aName,bool isIn) const
{
    return DPBlockInstr().FullDirInOut(isIn) + PREFIX_RIG_BL + aName + "." + GlobTaggedNameDefSerial();
}

cIrbCal_Block *  cPhotogrammetricProject::ReadRigBoI(const std::string & aName,bool SVP) const
{
    std::string aFullName  = NameRigBoI(aName,IO::In);
    cIrbCal_Block * aRes = new cIrbCal_Block(aName);

    if (! ExistFile(aFullName))  // if it doesnt exist and we are OK, it return a new empty bloc
    {
        MMVII_INTERNAL_ASSERT_User_UndefE(SVP,"cIrbCal_Block file dont exist");
    }
    else
    {
        ReadFromFile(*aRes,aFullName);
    }

    return aRes;
}

void   cPhotogrammetricProject::SaveRigBoI(const cIrbCal_Block & aBloc) const
{
      SaveInFile(aBloc,NameRigBoI(aBloc.NameBloc(),IO::Out));
}

std::vector<std::string>  cPhotogrammetricProject::ListBlockExisting() const
{
    std::vector<std::string> aRes;

    std::vector<std::string>  aVec =  GetFilesFromDir
                                    (
                                        DPBlockInstr().FullDirIn(),
                                        AllocRegex(PREFIX_RIG_BL + ".*" + "." + GlobTaggedNameDefSerial())
                                     );

    for (const auto & aName : aVec)
    {
        aRes.push_back(LastPrefix(aName).substr(PREFIX_RIG_BL.length()));
    }
    return aRes;
}



}; // MMVII

