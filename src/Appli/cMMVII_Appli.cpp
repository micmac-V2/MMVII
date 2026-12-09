#include "cMMVII_Appli.h"
#include "MMVII_Sys.h"
#include "MMVII_ErrContext.h"
#include "MMVII_DeclareCste.h"
#include "MMVII_Tpl_ElemStrToVal.h"
#include "MMVII_Sensor.h"

#include <thread>
#include <mutex>

namespace MMVII
{



extern std::string MMVII_SysTempDir();   ///< defined in uti_sysdep.cpp

cAppliBenchAnswer cMMVII_Appli::BenchAnswer() const
{
   return cAppliBenchAnswer(false,0.0);
}


int  cMMVII_Appli::ExecuteBench(cParamExeBench &)
{
    MMVII_INTERNAL_ERROR("No Bench for"+ mSpecs.Name());
    return EXIT_FAILURE;
}



/*  ============================================== */
/*                                                 */
/*                cColStrAObl                      */
/*                                                 */
/*  ============================================== */


const  cColStrAObl::tCont & cColStrAObl::V() const {return mV;}
cColStrAObl &  cColStrAObl::operator << (const std::string & aVal) {mV.push_back(aVal); return *this;}
void cColStrAObl::clear() {mV.clear();}
cColStrAObl::cColStrAObl() {}


/*  ============================================== */
/*                                                 */
/*                cColStrAOpt                      */
/*                                                 */
/*  ============================================== */


const  cColStrAOpt::tCont & cColStrAOpt::V() const {return mV;}
cColStrAOpt &  cColStrAOpt::operator << (const t2S & aVal) {mV.push_back(aVal); return *this;}
void cColStrAOpt::clear() {mV.clear();}
cColStrAOpt::cColStrAOpt() {}

const cColStrAOpt cColStrAOpt::Empty;

cColStrAOpt::cColStrAOpt(cExplicitCopy,const cColStrAOpt& aCSAO)  :
  mV (aCSAO.mV)
{
}

/*  ============================================== */
/*                                                 */
/*                cColStrAOpt                      */
/*                                                 */
/*  ============================================== */

cParamCallSys::cParamCallSys() :
    mSpec(nullptr)
{
}

cParamCallSys::cParamCallSys(const cSpecMMVII_Appli & aSpec,bool A2FirsAgrs) :
   mSpec   (&aSpec)
{
    if (A2FirsAgrs)
    {
        AddArgs(cMMVII_Appli::FullBin());
        AddArgs(aSpec.Name());
    }
}


void cParamCallSys::AddMMVIIArgsOpt(const std::string & aName,const std::string & aVal)
{
    // what would be the rationnal to add MMVII-style if not a MMVII command
    MMVII_INTERNAL_ASSERT_always(mSpec,"No spec in  cParamCallSys::AddMMVIIArgsOpt");

    AddArgs(aName+"="+aVal);
}

void cParamCallSys::AddMMVIIArgsOpt(eTA2007 aMode,bool isIn,const std::string & aVal)
{
    AddMMVIIArgsOpt
    (
       // std::string(IsIn ? "In" : "Out") + E2Str(aMode),
        cDirsPhProj::DefNameArgOpt(aMode,isIn),
        aVal
    );
}


void cParamCallSys::AddMMVIIArgsOptIfInit(const cDirsPhProj& aDP,bool isIn)
{
    if (aDP.DirIsInit(isIn) )
    {
        AddMMVIIArgsOpt(aDP.Mode(),isIn,aDP.DirInOut(isIn));
    }
}

void cParamCallSys::AddMMVIIAllTiepInInit(const cPhotogrammetricProject& aPhP)
{
    for (const auto & aPtrDP : aPhP.AllDpTieP())
        AddMMVIIArgsOptIfInit(*aPtrDP,true);
}

void cParamCallSys::AddOneArgOfAppli(const cMMVII_Appli & anAppli,const std::string & aName)
{
    if (aName.size()==1 && isdigit(aName[0]))
    {
         const auto & aVal = anAppli.ArgObl()[aName[0]-'0']->NameVal();        ///< Mandatory args
         AddArgs(aVal);
    }
    else
    {
         bool GotArg = false;
         for (const auto & anArg : anAppli.ArgFac().Vec())
         {
             if (anArg->Name()==aName)
             {
                 GotArg = true;
                 if (anArg->NbMatch())
                    AddMMVIIArgsOpt(aName,anArg->NameVal());
             }
         }
         if (!GotArg)
         {
             MMVII_INTERNAL_ERROR("AddOneArgOfAppli name don exist in appli "+ aName);
         }
    }
}
void cParamCallSys::AddArgsOfAppli(const cMMVII_Appli &anAppli,const std::vector<std::string> & aVNumOrNames)
{
    for (const auto & aName : aVNumOrNames)
        AddOneArgOfAppli(anAppli,aName);
}


void cParamCallSys::AddOneMandArgOfAppli(const cMMVII_Appli &anAppli,int aK)
{
    AddOneArgOfAppli(anAppli,ToStr(aK));
}
void cParamCallSys::AddMandArgsOfAppli(const cMMVII_Appli &anAppli,const std::vector<int> aVNum)
{
   for (const auto & aNum : aVNum)
       AddOneMandArgOfAppli(anAppli,aNum);
}
void cParamCallSys::AddAllMandArgsOfAppli(const cMMVII_Appli &anAppli)
{
     for (size_t aK=0 ; aK< anAppli.ArgObl().size() ; aK++)
         AddOneMandArgOfAppli(anAppli,aK);
}


int cParamCallSys::Execute(bool forceExternal) const
{
   if (mSpec && !forceExternal)
   {
        int aRes = mSpec->AllocExecuteDestruct(mArgv);
       return aRes;
   }
   else
   {
       int aRes = GlobSysCall(*this,false);
       return aRes;
   }
}

void cParamCallSys::AddNoMsg()
{
     AddMMVIIArgsOpt("StdOut","NONE");
}
int cParamCallSys::ExecuteWithoutMsg(bool ShowCom)
{
    AddNoMsg();
    if (ShowCom)
   {
       StdOut() << "cParamCallSys::Execute=[ " << Com() << " ]\n";
   }
   return   Execute(true);
}


#if (THE_MACRO_MMVII_SYS==MMVII_SYS_L || THE_MACRO_MMVII_SYS==MMVII_SYS_A)
static std::string QuoteCmdLine(const std::string& aParam)
{
    constexpr const char* SingleQuoting="!$`\\";
    constexpr const char* DoubleQuoting=" \t~#*?()[]{}<>;&|\"";

    if (aParam.size() == 0)
        return "\"\"";
    if (aParam.find_first_of(SingleQuoting) != std::string::npos) {
           std::string result="'";
           for (const auto& c: aParam) {
               if (c=='\'')
                   result += "'\\''";
               else
                   result += c;
           }
           return result + "'";
    }
    if (aParam.find_first_of(DoubleQuoting) != std::string::npos) {
           std::string result="\"";
           for (const auto& c: aParam) {
               if (c=='"')
                   result += "\\\"";
               else
                   result += c;
           }
           return result + "\"";
    }
    return aParam;
}

#elif (THE_MACRO_MMVII_SYS==MMVII_SYS_W)
static std::string QuoteCmdLine(const std::string& aParam)
{
    constexpr const char* DoubleQuoting=" \t*?&|()<>^\"";

    if (aParam.size() == 0)
        return "\"\"";
    if (aParam.find_first_of(DoubleQuoting) != std::string::npos) {
           std::string result="\"";
           for (const auto& c: aParam) {
               if (c=='"')
                   result += "\\\"";
               else
                   result += c;
           }
           return result + "\"";
    }
    return aParam;
}
#else
#   error Invalid value for macro THE_MACRO_MMVII_SYS
#endif

void cParamCallSys::AddArgs(const std::string & aNewArg)
{
   if (mArgv.size() != 0)
       mCom += " ";
   mCom += QuoteCmdLine(aNewArg);
   mArgv.push_back(aNewArg);
}

const std::string &  cParamCallSys::Com() const
{
   return mCom;
}


/*  ============================================== */
/*                                                 */
/*                cMMVII_Appli                     */
/*                                                 */
/*  ============================================== */

// May be used again for testing value inside initialization
/*
template <class Type> Type PrintArg(const Type & aVal,const std::string & aName)
{
    Std Out() << " For " << aName << " V=" << aVal << "\n";
    return aVal;
}
*/

// ========================= 3 Main function :
//
//        cMMVII_Appli::~cMMVII_Appli()
//        cMMVII_Appli::cMMVII_Appli ( int argc, char ** argv, const cSpecMMVII_Appli & aSpec)
//        void cMMVII_Appli::InitParam() => main initialisation must be done after Cstrctor as call virtual methods


std::set<cObj2DelAtEnd *>       cMMVII_Appli::mVectObj2DelAtEnd;

std::mutex AMutexAddObj2DelAtEnd;
void cMMVII_Appli::AddObj2DelAtEnd(cObj2DelAtEnd * aPtrO)
{
    AMutexAddObj2DelAtEnd.lock();

    mVectObj2DelAtEnd.insert(aPtrO);

    AMutexAddObj2DelAtEnd.unlock();
}

void cMMVII_Appli::ToDoBeforeDestruction()
{
   // Merge report call virtual methode :q

   DoMergeReport();

}

cMMVII_Appli::~cMMVII_Appli()
{
  ///  std::cout<<  "KILLLLLAPPLY " << mSpecs.Name() << "\n"; getchar();

   // Maybe part, or all, the remaining can/should be done in ToDoBeforeDestruction ...
   if (mMainAppliInsideP)
   {
        for (auto  aPtrO : mVectObj2DelAtEnd)
            delete aPtrO;
   }

   if (mForExe)
   {
      if (! mModeHelp && !mModeArgsSpec)
      {
         RenameFiles(NameFileLog(false),NameFileLog(true));
         LogCommandOut(NameFileLog(true),false);
      }

      if (mGlobalMainAppli)
      {
         LogCommandOut(mFileLogTop,true);
      }
   }

   msInDstructor = (TheStackAppli.size()<=1);  // avoid problem with StdOut
   // if (msInDstructor) FreeRandom();   // Free memory only top called do it
   if(mForExe)
   {
      AssertInitParam();
      // ======= delete mSetInit;
      mArgObl.clear();
      mArgFac.clear();
   }


   MMVII_INTERNAL_ASSERT_strong(ExistAppli(),"check in Appli Destructor");
   MMVII_INTERNAL_ASSERT_strong(this==TheStackAppli.back(),"check in Appli Destructor");
   TheStackAppli.pop_back();
   mStdCout.Clear();
   mStdCerr.Clear();   // mFileStdOut is shared with mStdCout, don't keep a reference on it
   // Verifie que tout ce qui a ete alloue a ete desalloue
   // cMemManager::CheckRestoration(mMemStateBegin);
   mMemStateBegin.SetCheckAtDestroy();
}

/*
static std::vector<std::string> InitFromArgcArgv(int argc, char ** argv)
{
   std::vector<std::string> aRes;
   for (int aK=0 ; aK<argc; aK++)
       aRes.push_back(argv[aK]);
   return aRes;
}
*/

template <class Type> const Type & MessageInCstr(const Type & aVal,const std::string & aMsg,int aLine)
{
    StdOut() << aMsg << " at line " << aLine << std::endl;
    return aVal;
}

cMMVII_Appli::cMMVII_Appli
(
      const std::vector<std::string> & aVArgcv,
      const cSpecMMVII_Appli & aSpec,
      tVSPO                    aVSPO
)  :
   cMMVII_Ap_CPU(),
   mMemStateBegin (cMemManager::CurState()),
   mArgv          (aVArgcv),
   mArgc          (mArgv.size()),
   mSpecs         (aSpec),
   mForExe        (true),
   mDirProject    (DirCur()),
   mFileLogTop    (""),
   mModeHelp      (false),
   mDoGlobHelp    (false),
   mDoInternalHelp(false),
   mModeArgsSpec  (false),
   mShowAll       (false),
   mLevelCall     (0),
   mKthCall       (0),
   mSetInit       (cExtSet<const void *>(eTySC::US)),
   mSetVarsSpecObl (cExtSet<const void *>(eTySC::US)),
   mSetVarsSpecFac (cExtSet<const void *>(eTySC::US)),
   mInitParamDone (false),
   mVMainSets     (NbMaxMainSets,tNameSet(eTySC::NonInit)),
   mResulMultiS   (EXIT_FAILURE),
   mRMSWasUsed    (false),
   mNumTagObjCr   (-1),
   mNumOutPut     (0),
   mOutPutV1      (false),
   mOutPutV2      (false),
   mHasInputV1    (false),
   mHasInputV2    (false),
   mStdCout       (std::cout),
   mStdCerr       (std::cerr),
   mSeedRand      (msDefSeedRand), // In constructor, don't use virtual, wait ...
   mShowUnusedDevKey (false),
   mExtendPattern (true),
   mShowTimePerThread (false),
   mVSPO          (aVSPO),
   mCarPPrefOut   (MMVII_StdDest),
   mCarPPrefIn    (MMVII_StdDest),
   mTiePPrefOut   (MMVII_StdDest),
   mTiePPrefIn    (MMVII_StdDest),
   mIsInBenchMode (false),
   mReportSubDir   (""),
   mPatternInitGMA (MMVII_NONE),
   mArgGlobHasBegun (false)
{
   mNumCallInsideP = TheNbCallInsideP;
   TheNbCallInsideP++;

   mMainAppliInsideP = (mNumCallInsideP==0);
   TheStackAppli.push_back(this);
   /// Minimal consistency test for installation, does the MicMac binary exist ?
   MMVII_INTERNAL_ASSERT_always(ExistFile(mFullBin),"Could not find MMVII binary (tried with " +  mFullBin + ")");
}


void cMMVII_Appli::InitMMVIIDirs(const std::string& aMMVIIDir)
{
    if (aMMVIIDir.length() == 0)
        return;

    mTopDirMMVII       = aMMVIIDir;
    MakeNameDir(mTopDirMMVII);
    mDirBinMMVII       = mTopDirMMVII + "bin" + StringDirSeparator();
    mFullBin           = mDirBinMMVII + MMVIIBin2007;
    mDirMicMacv2       = mTopDirMMVII;
    mDirTestMMVII      = mDirMicMacv2 + MMVIITestDir;
    mDirRessourcesMMVII      = mDirMicMacv2 + MMVIIRessourcesDir;
    mDirHelpByCmd            = mDirRessourcesMMVII+ MMVIIHelpByCmdDir;
    mDirLocalParameters      = mDirMicMacv2 + MMVIILocalParametersDir;
    //  The temporary files of the benches are put outside the MMVII installation,
    //  which may well be read only : multi user install or a container
    mTmpDirTestMMVII   = MMVII_SysTempDir();
    MakeNameDir(mTmpDirTestMMVII);
    mTmpDirTestMMVII  += MMVIITestDir;
    mInputDirTestMMVII = mDirTestMMVII + "Input" + StringDirSeparator();
}

const std::vector<eSharedPO>    cMMVII_Appli::EmptyVSPO;  ///< Deafaut Vector  shared optional parameter
bool cMMVII_Appli::mIsMultiThread = false;
void cMMVII_Appli::SetMultiThread(bool isMuliThread)
{
   mIsMultiThread = isMuliThread;
}
bool cMMVII_Appli::IsMultiThread() {return mIsMultiThread;}



/// This one is always std:: cout, to be used by StdOut and cMMVII_Appli::StdOut ONLY

cMultipleOfs & StdStdOut()
{
// Dont know why, destruction of static object at end fails on Mac
#if (THE_MACRO_MMVII_SYS == MMVII_SYS_A)
   static cMultipleOfs * aPtrMOfs = new cMultipleOfs(std::cout);
   return *aPtrMOfs;
#else
   static cMultipleOfs aMOfs(std::cout);
   return aMOfs;
#endif
}

/// Same as StdStdOut, for error output : always std::cerr

cMultipleOfs & StdStdErr()
{
// Dont know why, destruction of static object at end fails on Mac
#if (THE_MACRO_MMVII_SYS == MMVII_SYS_A)
   static cMultipleOfs * aPtrMOfs = new cMultipleOfs(std::cerr);
   return *aPtrMOfs;
#else
   static cMultipleOfs aMOfs(std::cerr);
   return aMOfs;
#endif
}

cMultipleOfs& StdOut()
{
   if (cMMVII_Appli::ExistAppli())
     return cMMVII_Appli::CurrentAppli().StdOut();
   return StdStdOut();
}
cMultipleOfs& HelpOut() {return StdOut();}
cMultipleOfs& ErrOut()
{
   if (cMMVII_Appli::ExistAppli())
     return cMMVII_Appli::CurrentAppli().ErrOut();
   return StdStdErr();
}



cMultipleOfs &  cMMVII_Appli::NC_StdOut()
{
   /// Maybe mStdCout not correctly initialized if we are in constructor or in destructor ?
   if ((!cMMVII_Appli::ExistAppli()) || msInDstructor)
      return StdStdOut();
   return mStdCout;
}
cMultipleOfs &  cMMVII_Appli::NC_ErrOut()
{
   /// Maybe mStdCerr not correctly initialized if we are in constructor or in destructor ?
   if ((!cMMVII_Appli::ExistAppli()) || msInDstructor)
      return StdStdErr();
   return mStdCerr;
}
cMultipleOfs &  cMMVII_Appli::HelpOut() {return StdOut();}
cMultipleOfs &  cMMVII_Appli::ErrOut() {return NC_ErrOut();}

cMultipleOfs &  cMMVII_Appli::StdOut() const
{
        return const_cast<cMMVII_Appli *>(this)->NC_StdOut();
}

bool cMMVII_Appli::OutIsNone() const {return mParamStdOut==MMVII_NONE;}

void TestMainSet(const cCollecSpecArg2007 & aVSpec,bool &aMain0,bool & aMain1)
{
    for (int aK=0 ; aK<int(aVSpec.size()) ; aK++)
    {
        std::string aNumPat;
        if (aVSpec[aK]->HasType(eTA2007::MPatFile,&aNumPat))
        {
             int aNum =   cStrIO<int>::FromStr(aNumPat);
             if (aNum==0)  aMain0 = true;
             if (aNum==1)  aMain1 = true;
        }
    }
}

bool   cMMVII_Appli::HasSharedSPO(eSharedPO aV) const
{
   return BoolFind(mVSPO,aV);
}

void cMMVII_Appli::SetNot4Exe()
{
   mForExe = false;
}

void cMMVII_Appli::BeginParamFacShared()
{
    /// MPD2ARGS

   if (! mArgGlobHasBegun)
   {
       mArgGlobHasBegun = true;
       mArgFac << cHeaderSectionArg("Shared Args",true) ;
   }
}

void cMMVII_Appli::InitParam(cGenArgsSpecContext *aArgsSpecs)
{
  //  StdOut() << "XXXXXXXXXXInitParam" << "\n";

  mSeedRand = DefSeedRand();
  mProfileName = GetProfileName();

  //  The colors of the messages are chosen by the profile, so it must be loaded before the
  //  arguments are parsed, else the parsing itself, its errors included, would print without
  //  any color. Only the first appli of the process does it, the profile is process-global.
  //  A "Profile=" on the command line is known only after the parsing, and is honored there.
  if (mMainAppliInsideP)
     InitProfile();

  cCollecSpecArg2007 & anArgObl = ArgObl(mArgObl); // Call virtual method
  cCollecSpecArg2007 & anArgFac = ArgOpt(mArgFac); // Call virtual method


  mInitParamDone = true;
  // MMVII_INTERNAL_ASSERT_always(msTheAppli==0,"cMMVII_Appli only one by process");
  // msTheAppli = this;

  // Check that  cCollecSpecArg2007 were used with the good values
  MMVII_INTERNAL_ASSERT_always((&anArgObl)==&mArgObl,"cMMVII_Appli dont respect cCollecSpecArg2007");
  MMVII_INTERNAL_ASSERT_always((&anArgFac)==&mArgFac,"cMMVII_Appli dont respect cCollecSpecArg2007");

  std::string aDP; // mDirProject is handled specially so dont put mDirProject in AOpt2007
                   // becauser  InitParam, it may change the correct value

  // Add common optional parameters
  cSpecOneArg2007::tAllSemPL aInternal{eTA2007::Internal,eTA2007::Global}; // just to make shorter lines
  cSpecOneArg2007::tAllSemPL aGlob{eTA2007::Global}; // just to make shorter lines
  cSpecOneArg2007::tAllSemPL aGlobHDV{eTA2007::Global,eTA2007::HDV}; // just to make shorter lines


  if (HasSharedSPO(eSharedPO::eSPO_CarPO))
  {
     BeginParamFacShared();
     mArgFac << AOpt2007(mCarPPrefOut,"CarPOut","Name for Output caracteristic points",{eTA2007::HDV});
  }
  if (HasSharedSPO(eSharedPO::eSPO_CarPI))
  {
     BeginParamFacShared();
     mArgFac << AOpt2007(mCarPPrefIn,"CarPIn","Name for Input caracteristic points",{eTA2007::HDV});
  }





  // To not put intervals in help/parameters when they are not usefull
  {
      bool HasMain0 = false;
      bool HasMain1 = false;
      TestMainSet(anArgObl,HasMain0,HasMain1);
      TestMainSet(anArgFac,HasMain0,HasMain1);
      if (HasMain0)
      {
        BeginParamFacShared();
        mArgFac <<  AOpt2007(mIntervFilterMS[0],GOP_Int0,"File Filter Interval, Main Set"  ,{eTA2007::Shared,{eTA2007::FFI,"0"}});
        mArgFac <<  AOpt2007(mTransfoFFI[0],"Pat"+GOP_Int0,"Pattern Transfo File Filter Interval, Main Set"  ,{eTA2007::Shared,{eTA2007::ISizeV,"[2,2]"}});
      }
      if (HasMain1)
      {
        mArgFac <<  AOpt2007(mIntervFilterMS[1],GOP_Int1,"File Filter Interval, Second Set",{eTA2007::Shared,{eTA2007::FFI,"1"}});
        mArgFac <<  AOpt2007(mTransfoFFI[1],"Pat"+GOP_Int1,"Pattern Transfo File Filter Interval, Main Set"  ,{eTA2007::Shared,{eTA2007::ISizeV,"[2,2]"}});
      }
  }

  //  MPD : test move here to use mModeHelp in add comment
  mNbMinusInHelp=0;
  // Test if we are in help mode
  for (int aKArg=0 ; aKArg<mArgc ; aKArg++)
  {
      const char * aArgK = mArgv[aKArg].c_str();
      while (*aArgK=='-')
      {
          mNbMinusInHelp++;
          aArgK++;
      }
      if (UCaseBegin("help",aArgK) )
      {
         mModeHelp = true;

         mDoGlobHelp = (*aArgK=='H');
         mDoInternalHelp = CaseSBegin("HE",aArgK);

         std::string aName;
         SplitStringAround(aName,mPatHelp,aArgK,'=',true,false);
      }
  }


  /// MPD2ARGS

  if (mDoGlobHelp)
      mArgFac << cHeaderSectionArg( "Global Args",true);

//  StdOut() << "mDoGlobHelpmDoGlobHelp " << mDoGlobHelp << "\n";

  if  (The_MMVII_DebugLevel >= The_MMVII_DebugLevel_InternalError_micro)
  {

      mArgFac
         <<  AOpt2007(mNumTagObjCr,"NTOC4ML","Num of tagged object at creation for memory leak",{eTA2007::Global});
  }
  mArgFac
      <<  AOpt2007(mNumOutPut,GOP_NumVO,"Num version for output format (1 or 2)",{eTA2007::Global,{eTA2007::Range,"[1,2]"}})
      <<  AOpt2007(mSeedRand,GOP_SeedRand,"Seed for random,if <=0 init from time",aGlobHDV)
      <<  AOpt2007(mExtendPattern,"ExtPatFile","Do we extend patterns for files (or interpret them literally)",aGlobHDV)
      <<  AOpt2007(mMapDevlopperSpecParam,"DevSpecParam","Key used by devloper for quick&dirty tuning",aGlobHDV)
      <<  AOpt2007(mShowUnusedDevKey,"ShowUnusedKeyDev","To konw which devloper's key are used in this command",aGlobHDV)
      <<  AOpt2007(msWithWarning,GOP_WW,"Do we print warnings",aGlobHDV)
      <<  AOpt2007(mNbProcAllowed,GOP_NbProc,"Number of process allowed in parallelisation",aGlobHDV)
      <<  AOpt2007(mShowTimePerThread,"ShowTimePerThread","Show per-thread breakdown in TimerSegm timing reports",aGlobHDV)
      <<  AOpt2007(aDP ,GOP_DirProj,"Project Directory",{eTA2007::DirProject,eTA2007::Global})
      <<  AOpt2007(mParamStdOut,GOP_StdOut,"Redirection of Ouput (+File for terminal and file output, 0File to reset file, "+ MMVII_NONE + " for no out)",aGlob)

      <<  AOpt2007
          (
              mProfileName,"Profile","Apply specific user profile for this command",
              {eTA2007::Global,eTA2007::HDV,{eTA2007::AllowedValues,ToS(GlobProfileNames())}}
           );

  /// MPD2ARGS

  if (mDoInternalHelp)
      mArgFac << cHeaderSectionArg("Internal Args",true);

   mArgFac
      <<  AOpt2007(mLevelCall,GIP_LevCall," Level Of Call",aInternal)
      <<  AOpt2007(mKthCall,GIP_KthCall," Ordre Of Call when multiple call",aInternal)
      <<  AOpt2007(mPatternInitGMA,GIP_PatternGMA,"Initial pattern of global main appli ",aInternal)
      <<  AOpt2007(mShowAll,GIP_ShowAll,"",aInternal)
      <<  AOpt2007(mPrefixGMA,GIP_PGMA," Prefix Global Main Appli",aInternal)
      <<  AOpt2007(mPrefix_TIM_GMA,GIP_TIM_GMA," Prefix for Time of Global Main Appli",aInternal)
      <<  AOpt2007(mDirProjGMA,GIP_DirProjGMA," Folder Project Global Main Appli",aInternal)
      <<  AOpt2007(mExecFrom,GIP_ExecFrom," Name of the frontend that launched this command",aInternal)
  ;

   // Check no header was added that is associated to nothing
   mArgFac.CheckNoWaitingHeadSA();

  // Check that names of optionnal parameters begin with alphabetic caracters
  for (const auto & aSpec : mArgFac.Vec())
  {
      aSpec->ReInit();
      if (!std::isalpha(aSpec->Name()[0]))
      {
         MMVII_INTERNAL_ASSERT_always
         (
             false,
             "Name of optional param must begin with alphabetic => ["+aSpec->Name()+"]"
         );
      }
  }

  // HERE WAS HELP INIT BEFORE MPD MOVE

  if (mModeHelp)
  {
      // The profile, required in mode help, was loaded before the parsing
      GenerateHelp();
      return;
  }

  if (aArgsSpecs) {
      mModeArgsSpec = true;
      GenerateArgsSpec(aArgsSpecs);
      return;
  }


  int aNbObl = mArgObl.size(); //  Number of mandatory argument expected
  int aNbArgGot = 0; // Number of  Arg received untill now
  bool Optional=false; // Are we in the optional phase of argument parsing

  // To be abble to process in  the same loop mandatory and optional
  std::vector<std::string> aVValues;
  tVecArg2007              aVSpec;

  //  Memorize this value was used in spec
  for (const auto  & aSpec : mArgFac.Vec())
       mSetVarsSpecFac.Add(aSpec->AdrParam());
  //  Memorize this value was used in spec
  for (const auto  & aSpec : mArgObl.Vec())
       mSetVarsSpecObl.Add(aSpec->AdrParam());


  for (int aKArg=0 ; aKArg<mArgc ; aKArg++)
  {
      Optional = (aNbArgGot>=aNbObl);
      // If --Name replace by Name, maybe usefull for completion
      if (Optional && (mArgv[aKArg][0]=='-') && (mArgv[aKArg][1]=='-'))
         mArgv[aKArg] = mArgv[aKArg].substr(2);

      const char * aArgK = mArgv[aKArg].c_str();
      if (aKArg<2)
      {
          //  mArgv[0] => MMVII
          //  mArgv[1] => the name of commmand
      }
      else
      {
          if (Optional)
          {
             // while '
             std::string aName,aValue;
             SplitStringAround(aName,aValue,aArgK,'=',true,false);
             int aNbSpecGot=0;
             // Look for spec corresponding to name
             for (const auto  & aSpec : mArgFac.Vec())
             {
                 // if (aSpec->Name() == aName)
                 if (UCaseEqual(aSpec->Name(),aName))
                 {
                    aNbSpecGot++;
                    aVSpec.push_back(aSpec);
                    // Several space have the same name
                    if (aNbSpecGot==2)
                    {
                        MMVII_INTERNAL_ASSERT_always(false,"\""+ aName +"\" is multiple in specification");
                    }
                    // Same name was used several time
                    if (aSpec->NbMatch() > 0 && (!aSpec->HasType(eTA2007::CanRepeat) || !aSpec->IsVector()))
                    {
                        MMVII_UserError(eTyUEr::eMulOptParam,"optional argument \""+aName +"\" is given several times, only a repeatable vector argument may be");
                    }
                    aSpec->IncrNbMatch();
                 }
             }
             // Name does not correspond to spec
             MMVII_INTERNAL_ASSERT_User
             (  aNbSpecGot!=0  ,eTyUEr::eBadOptParam,
                aValue.empty() && (std::string(aArgK).find('=')==std::string::npos) ?
                  "unexpected argument [" + aName + "] for command " + mSpecs.Name() + ": it takes " + ToS(aNbObl)
                  + " mandatory arguments, any further one must be written Name=Value"
                : "\""+aName +"\" is not an optional argument of command " + mSpecs.Name()
                  + MMVII_ERR_HINT "the name may be misspelled, or a mandatory argument may be missing before it");

             aVValues.push_back(aValue);
          }
          else
          {
             aVValues.push_back(aArgK);
             aVSpec.push_back(mArgObl[aNbArgGot]);
          }
          aNbArgGot ++;
      }
  }

  size_t aNbArgTot = aVValues.size();

  if (aNbArgGot < aNbObl)
  {
      // Tolerance, like in mmv1, no arg generate helps
      if (aNbArgGot==0)
      {
         mModeHelp = true;  // else Exe() will be executed !!
         GenerateHelp();
         return;
      }
      std::string aExpected;  // the mandatory arguments, in order
      for (const auto & aSpec : mArgObl.Vec())
          aExpected += "\n   - " + aSpec->Com() + " (" + aSpec->NameType() + ")";
      MMVII_UserError
      (
          eTyUEr::eInsufNbParam,
          "Not enough arguments for command " + mSpecs.Name() + ": expecting " + ToS(aNbObl)
          + " mandatory, got only " +  ToS(aNbArgGot) + ". Expected, in order :" + aExpected
      );
  }
  MMVII_INTERNAL_ASSERT_always(aNbArgTot==aVSpec.size(),"Interncl check size Value/Spec");


  // First compute the directory of project that may influence all other computation
     // Try with Optional value
  {
// StdOut() << " DDPP " << __LINE__ << " DP=" << mDirProject << "\n";
      bool HasDirProj=false;
     for (size_t aK=0 ; aK<aNbArgTot; aK++)
     {
        if (aVSpec[aK]->HasType(eTA2007::DirProject))
        {
           MMVII_INTERNAL_ASSERT_always(!HasDirProj,"Multiple dir project");
           HasDirProj = true;
           MakeNameDir(aVValues[aK]);
           mDirProject = aVValues[aK];
        }
     }
 //StdOut() << " DDPP " << __LINE__ << " DP=" << mDirProject << "\n";


     {
         bool HasFileDirProj = false;
         for (size_t aK=0 ; aK<aNbArgTot; aK++)
         {
            if (aVSpec[aK]->HasType(eTA2007::FileDirProj))
            {
               MMVII_INTERNAL_ASSERT_always(!HasFileDirProj,"Multiple file dir project");
               if (!HasDirProj)
                  mDirProject = DirOfPath(aVValues[aK],false);
               else
               {
                  // More or less a limit case, dont know really what must be accepted
             // MPD MODIF if HasDirProj was forced, it overrid potential FileDirProj
                   aVValues[aK] = mDirProject + aVValues[aK];
             //     mDirProject = DirOfPath(aVValues[aK],false);
               }
               HasFileDirProj = true;
            }
         }
     }
  }

//StdOut() << " DDPP " << __LINE__ << " DP=" << mDirProject << "\n";

  // Add a "/" at end  if necessary
  MakeNameDir(mDirProject);

  //  Initialize the paramaters
  for (size_t aK=0 ; aK<aNbArgTot; aK++)
  {
      // Parsing errors are reported with the argument concerned
      MMVII_ERR_CONTEXT
      (
          (aVSpec[aK]->Name().empty() ? "mandatory argument " + ToS(int(aK+1)) + " (" + aVSpec[aK]->Com() + ")"
                                      : "optional argument " + aVSpec[aK]->Name())
          + ", value given : [" + aVValues[aK] + "]"
      );
      aVSpec[aK]->InitParam(aVValues[aK],! IsInit(aVSpec[aK]->AdrParam()));
      mSetInit.Add(aVSpec[aK]->AdrParam()); ///< Memorize this value was initialized
  }
  mNbProcAllowed = std::min(mNbProcAllowed,mNbProcSystem); ///< avoid greedy/gluton user
  if (mShowTimePerThread)
  {
      // this appli's timer, and every cTimerSegm created from now on
      cTimerSegm::SetDefaultShowPerThread(true);
      TimeSegm().SetShowPerThread(true);
  }
  mMainProcess   = (mLevelCall==0);
  mGlobalMainAppli = mMainProcess && mMainAppliInsideP;
  // Compute an Id , unique and (more or less ;-) understandable
  // tINT4 aIT0 = round_ni(mT0);
  mPrefixNameAppli =   std::string("MMVII")
                     + std::string("_Tim")  + StrIdTime()
                     + std::string("_Num")  + ToStr(mNumCallInsideP)
                     + std::string("_Pid")  + ToStr(mPid)
                     + std::string("_") + mSpecs.Name()
                   ;
   if (mGlobalMainAppli)  // Pour communique aux sous process
   {
       mPrefixGMA  = mPrefixNameAppli;
       mPrefix_TIM_GMA = StrIdTime();
       mDirProjGMA = mDirProject;
   }

   if (IsInit(&mNumTagObjCr))
   {
       cMemCountable::SetTaggedObjectAtCreation(mNumTagObjCr);
   }

  // Manange OutPut redirection
  if (IsInit(&mParamStdOut))
  {
     const char * aPSO = mParamStdOut.c_str();
     bool aModeFileInMore = false;
     bool aModeAppend = true;

     // Do it twice to accept 0+ and +0
     for (int aK=0 ; aK<2 ; aK++)
     {
         //  StdOut=0File.txt => Put in file, erase it before
         if (aPSO[0]=='0')
         {
            aModeAppend = false;
            aPSO++;
         }
         //  StdOut=+File.txt => redirect output in file and in console
         //  StdOut=0+File.txt => work also
         if (aPSO[0]=='+')
         {
            aModeFileInMore = true;
            aPSO++;
         }
     }
     // If not on console, supress std:: cout which was in mStdCout
     //  std::cerr is kept in mStdCerr : redirecting the output must not hide the errors
     if (! aModeFileInMore)
     {
         mStdCout.Clear();
     }
     // Keyword NONE means no out at all
     if (MMVII_NONE != aPSO)
     {
         mFileStdOut.reset(new cMMVII_Ofs(aPSO,aModeAppend ? eFileModeOut::AppendText : eFileModeOut::CreateText));
         // separator between each process , to refine ... (date ? Id ?)
         mFileStdOut->Ofs() << "  " << CommandOfMain().Com() << "\n";
         mFileStdOut->Ofs() << "  begining at : " <<  StrDateCur() << "\n";
         mFileStdOut->Ofs() << "=============================================" << std::endl;
         mStdCout.Add(mFileStdOut->Ofs());
         //  Same handle in both, so that output and errors are interleaved in their real order
         mStdCerr.Add(mFileStdOut->Ofs());
     }
     else
     {
         mStdCerr.Clear();   // no out at all means errors too
     }
  }

  // If mNumOutPut was set, fix the output version
  if (IsInit(&mNumOutPut))
  {
     if (mNumOutPut==1)
        mOutPutV1 = true;
     else if (mNumOutPut==2)
        mOutPutV2 = true;
     else
     {
         MMVII_INTERNAL_ASSERT_always(false,"Output version must be in {1,2}, got: "+ToStr(mNumOutPut));
     }
  }


  // Test the size of vectors vs possible specifications in
  for (size_t aK=0 ; aK<aNbArgTot; aK++)
  {
      std::string aSpecSize;
      // If the arg contains the semantic
      if (aVSpec[aK]->HasType(eTA2007::ISizeV,&aSpecSize))
      {
         aVSpec[aK]->CheckSize(aSpecSize);  // Then test it
      }


      std::string aNameTag;
      if (aVSpec[aK]->HasType(eTA2007::XmlOfTopTag,&aNameTag))
      {
         if (!IsFileGivenTag(true,aVValues[aK],aNameTag))
         {
               MMVII_UserError(eTyUEr::eBadXmlTopTag,"[" + aVValues[aK] + "] is not an existing xml file of main tag <" + aNameTag + ">");
                              // IntervalOk=" + anArg + " Got=" + ToStr(int(aVal.size())));
         }
         //        MMVII_UsersErrror(eTyUEr::eBadSize4Vect,"IntervalOk=" + anArg + " Got=" + ToStr(int(aVal.size())));
         // aVSpec[aK]->CheckSize(aSpecSize);  // Then test it
      }
      // XmlOfTag,
  }


  // Analyse the possible main patterns
  for (size_t aK=0 ; aK<aNbArgTot; aK++)
  {
      std::string aNumPat;
      // Test the semantic
      if (aVSpec[aK]->HasType(eTA2007::MPatFile,&aNumPat))
      {
         int aNum =   cStrIO<int>::FromStr(aNumPat);
         // Check range
         CheckRangeMainSet(aNum);

         mPatOfMS[aNum] = aVValues[aK];
         // don't accept multiple initialisation
         if (!mVMainSets.at(aNum).IsInit())
         {
            // mVMainSets.at(aNum)= SetNameFromString(mDirProject+aVValues[aK],true);
            if (mExtendPattern)
            {
        // StdOut() << "LLLLLL=" << __LINE__  << mDirProject << "##" << aVValues[aK] << "\n";
                 mVMainSets.at(aNum)= SetNameFromString(mDirProject+FileOfPath(aVValues[aK],false),true);
            }
            else
            {
                mVMainSets.at(aNum)=  tNameSet (eTySC::US);
                mVMainSets.at(aNum).Add(aVValues[aK]);
            }

            //  Filter with interval
            {
               const std::string & aNameInterval = mIntervFilterMS[aNum];
               if (IsInit(&aNameInterval))
               {
                   // JOE
                   cPatternTransfo aPat(mTransfoFFI[aNum]);
                   mVMainSets.at(aNum).Filter(Str2Interv<std::string>(aNameInterval),aPat);
                   // mVMainSets.at(aNum).Filter(Str2Interv<std::string>(aNameInterval));
               }
            }
            // Test non empty
            if (! AcceptEmptySet(aNum) && (mVMainSets.at(aNum).size()==0))
            {
                // if we are in a recall mode, posibly pattern comes file xml, and file insid can be un-existent
                if (mLevelCall>0)
                {
                    mVMainSets.at(aNum).Add(aVValues[aK]);
                }
                else
                {
                    MMVII_UserError
                    (
                       eTyUEr::eEmptyPattern,
                       "No file matches [" +aVValues[aK] + "] (searched in project directory [" + mDirProject + "])"
                    );
                }
            } else if (mVMainSets.at(aNum).size() == 1){
                // If only 1 file matches the pattern, we replace the pattern in this arg by the matched file
                // If RunMultiSet is called, the Appli can use this arg name to retrieve the file
                // (if not doing this, arg will be the pattern (i.e ".*.tif") and the appli will fail to open that)
                aVSpec.at(aK)->InitParam(UniqueStr(aNum),true);
            }
         }
         else
         {
            MMVII_INTERNAL_ASSERT_always(false,"Multiple main set im for num:"+ToStr(aNum));
         }
      }
  }
  // Check validity of main set initialization
  for (int aNum=0 ; aNum<NbMaxMainSets ; aNum++)
  {
      // Why should user init interval if there no set ?
      if (IsInit(&mIntervFilterMS[aNum]) && (!  mVMainSets.at(aNum).IsInit()))
      {
         MMVII_UserError(eTyUEr::eIntervWithoutSet,"Interval without filter for num:"+ToStr(aNum));
      }
      if (aNum>0)
      {
         // would be strange to have Mainset2 without MainSet1; probably if this occurs
         // the fault would be from programer's side (not sure)
         if ((! mVMainSets.at(aNum-1).IsInit() ) && ( mVMainSets.at(aNum).IsInit()))
         {
            MMVII_INTERNAL_ASSERT_always(false,"Main set, init for :"+ToStr(aNum) + " and non init for " + ToStr(aNum-1));
         }
      }
  }


  // MakeNameDir(mDirProject);

  // Print the info, debugging
  if (mShowAll)
  {
     // Print the value of all parameter
     for (size_t aK=0 ; aK<aNbArgTot; aK++)
     {
         HelpOut() << aVSpec[aK]->Name()  << " => {: " << aVValues[aK] << " :}" << std::endl;
     }
     HelpOut() << "---------------------------------------" << std::endl;
     HelpOut() << "IS INIT  DP: " << IsInit(&aDP) << std::endl;
     HelpOut() << "DIRPROJ=[" << mDirProject << "]" << std::endl;


     if (1)
     {
        StdOut() << " NB-Obl=" <<  mArgObl.size() << " Nb-Opt=" << mArgFac.size() << "\n";

        for (const auto & anArgO : mArgObl.Vec() )
        {
            StdOut() << " OBL=[" << anArgO->Name() << "] [" << " " << anArgO->Value()  << "]\n";
        }
        StdOut() << " ------------------------------\n";
        for (const auto & anArgF : mArgFac.Vec() )
        {
            if (anArgF->NbMatch())
               StdOut() << " OBL=[" << anArgF->Name() << "] [" << anArgF->NameVal()  << "]\n";
        }
     }
  }

    // By default, if calls is done at top level, assure that everything is init
  if (mSeedRand<=0)
  {
     mSeedRand =  std::chrono::system_clock::to_time_t(mT0);
  }

  //  The profile was loaded before the parsing, reload it only when the user explicitly asked
  //  for another one, which could not be known then
  if (mMainAppliInsideP && IsInit(&mProfileName))
  {
      InitProfile();
  }

  if (mParamProfile.HasKey("NbProcMax") && !IsInit(&mNbProcAllowed))
  {
      auto aNbProcMax = mParamProfile.Get<int>("NbProcMax",mNbProcAllowed);
      if (aNbProcMax > 0)
      {
          mNbProcAllowed = std::min(mNbProcAllowed,aNbProcMax);
      }
  }


  // Don't fully initialize project if this appli is a special MMVII management applu
  const auto aFeatures = mSpecs.Features();
  if (std::find(aFeatures.cbegin(), aFeatures.cend(), eApF::ManMMVII) != aFeatures.cend()) {
    // MPD : j'avais par erreur mis ce tag, et perdu bcp de temps a comprendre, a voir si ca pollue pas trop ??
      // FINALEMENT SUPPRIME PK EMPECHE LES COMPLETION AUTO ...
 //    StdOut() << " *************** MANAGEMENT APPLI EXIT BEFORE FULL INITi *******************\n";
     mForExe = false;   // Don't do special cleaning in cMMVII_Appli destructor
     return;
  }

  mFileLogTop = mDirProject + MMVII_LogFile;

  if (mGlobalMainAppli)
  {
     InitProject();
  }
  if (!mModeHelp)
     LogCommandIn(NameFileLog(false),false);

}

std::string cMMVII_Appli::AppliDevloperSpecValue(const std::string & aKey,const std::string & aComment) const
{
    const auto & anIter = mMapDevlopperSpecParam.find(aKey);

    if (anIter == mMapDevlopperSpecParam.end())
    {
        if (mShowUnusedDevKey && (! BoolFind(mUnusedKeyPrinted,aKey)))
        {
            mUnusedKeyPrinted.insert(aKey);
            StdOut() << Color::warning <<  "-- Key-Dev unused : "
                     << Color::end << aKey
                     << Color::descr <<  " [" << aComment << "]"
                     << Color::end   <<   "\n";
        }
        return MMVII_NONE;
    }
    return anIter->second;
}
bool cMMVII_Appli::ShowUnusedDevKey() const {return mShowUnusedDevKey;}

std::string AppliDevloperGetSpecValue(const std::string & aKey,const std::string & aComment)
{
    return cMMVII_Appli::CurrentAppli().AppliDevloperSpecValue(aKey,aComment);
}

bool ShowUnusedDevKey() {return cMMVII_Appli::CurrentAppli().ShowUnusedDevKey(); }

bool AppliDevloperHasSpecValue(const std::string & aKey)
{
    return    AppliDevloperGetSpecValue(aKey) != MMVII_NONE;
}

bool AppliDevloperGetBoolSpecValue(const std::string & aKey,const std::string & aComment)
{
    std::string aVal = AppliDevloperGetSpecValue(aKey,aComment);
    if (aVal==MMVII_NONE)
        return false;
    return cStrIO<bool>::FromStr(aVal);
}



const cSpecMMVII_Appli & cMMVII_Appli::Specs() const {return mSpecs;}


// const  std::string & cMMVII_Appli::UserName() {return mParamProfile.mUserName;}


tPtrArg2007 cMMVII_Appli::AOptBench()
{
     return   AOpt2007(mIsInBenchMode,GIP_BenchMode,"Is the command executed in bench mode",{eTA2007::Internal,eTA2007::HDV});
}




std::string cMMVII_Appli::NameFileLog(bool Finished) const
{
   return
              //mDirProject
               mDirProjGMA
             + TmpMMVIIDirGlob
             + TmpMMVIIProcSubDir
             + mPrefixGMA + StringDirSeparator()
             + mPrefixNameAppli
             + std::string(Finished ? "_Ok" : "_InProcess")
             + std::string(".txt")
          ;
}

std::string cMMVII_Appli::PrefixPCar(const std::string & aNameIm,const std::string & aPref) const
{
   return mDirProject +TmpMMVIIDirPCar + aNameIm + "/" + aPref;
}
std::string cMMVII_Appli::PrefixPCarOut(const std::string & aNameIm) const
{
   return PrefixPCar(aNameIm,mTiePPrefOut);
}
std::string cMMVII_Appli::PrefixPCarIn(const std::string & aNameIm) const
{
   return PrefixPCar(aNameIm,mTiePPrefIn);
}

std::string cMMVII_Appli::NamePCarImage(const std::string & aNameIm,eTyPyrTieP aType,const std::string & aSpecific,const cPt2di & aTile) const
{
   return NamePCarGen(aNameIm,eModeOutPCar::eMOPC_Image,aType,false,aSpecific,aTile);
}

std::string  cMMVII_Appli::NamePCar
             (const std::string & aNameIm,eModeOutPCar aMode,eTyPyrTieP aType,bool Input,bool IsMax,const cPt2di & aTile) const
{
   return NamePCarGen(aNameIm,aMode,aType,Input,(IsMax ? "Max" : "Min"),aTile);
}

std::string  cMMVII_Appli::StdNamePCarIn(const std::string & aNameIm,eTyPyrTieP aType,bool IsMax) const
{
    return NamePCar(aNameIm,eModeOutPCar::eMNO_BinPCarV2,aType,true,IsMax,cPt2di(-1,-1));
}



std::string  cMMVII_Appli::NamePCarGen
             (
                  const std::string & aNameIm,
                  eModeOutPCar        aMode,
                  eTyPyrTieP          aType,
                  bool InPut,
                  const std::string & aSpecific,
                  const cPt2di & aTile
             ) const
{
    std::string aPref = (InPut ? PrefixPCarIn(aNameIm) : PrefixPCarOut(aNameIm));

    std::string  aStrMode;
    std::string  aPost;

    if (aMode==eModeOutPCar::eMOPC_Image)
    {
        aStrMode = "Ima";
        aPost    = "tif";
    }
    else if (aMode==eModeOutPCar::eMNO_PCarV1)
    {
        aStrMode = "V1AimePCar";
        aPost    = "dmp";
    }
    else if (aMode==eModeOutPCar::eMNO_BinPCarV2)
    {
        aStrMode = "V2AimePCar";
        aPost    = "dmp";
    }
    else if (aMode==eModeOutPCar::eMNO_XmlPCarV2)
    {
        aStrMode = "V2AimePCar";
        aPost    = "xml";
    }

    std::string aMinus("-");

    std::string  aStrTile;
    if (aTile.x()>=0)
    {
         aStrTile =  "-Tile" + ToStr(aTile.x())+ "_"+ ToStr(aTile.y());
    }

    std::string aRes =    aPref
                        + aMinus + aStrMode
                        + aMinus + E2Str(aType)
                        + aMinus + aSpecific
                        + aStrTile
                        + "." +  aPost;

    return aRes;
}


// Is called only when global main applu
void cMMVII_Appli::InitProject()
{
   // Create Dir for tmp file, process etc ...
   std::string aDir = mDirProject+TmpMMVIIDirGlob;
   CreateDirectories(aDir);

   // Create Dir for Caracteristic point, if Appli output them
   if (HasSharedSPO(eSharedPO::eSPO_CarPO))
   {
      CreateDirectories(mDirProject +TmpMMVIIDirPCar);
   }

   aDir += TmpMMVIIProcSubDir;
   CreateDirectories(aDir);

   if (! mModeHelp)
   {
      aDir += mPrefixNameAppli;
      CreateDirectories(aDir);
      LogCommandIn(mFileLogTop,true);
   }
}

void cMMVII_Appli::LogCommandIn(const std::string & aName,bool MainLogFile)
{
    if (aName == "")
      return;
   cMMVII_Ofs  aOfs(aName,eFileModeOut::AppendText);
   aOfs.Ofs() << "========================================================================\n";
   aOfs.Ofs() << "  Id : " <<  mPrefixNameAppli << "\n";
   aOfs.Ofs() << "  begining at : " <<  StrDateCur() << "\n\n";
   aOfs.Ofs() << "  " << CommandOfMain().Com() << "\n\n";
   aOfs.Ofs().close();
}

void cMMVII_Appli::LogCommandOut(const std::string & aName,bool MainLogFile)
{
   if (aName == "")
      return;
   cMMVII_Ofs  aOfs(aName,eFileModeOut::AppendText);
   // Add id, if several process were throw in // there is a mix and we no longer know which was closed
   aOfs.Ofs() << "  ending correctly at : " <<  StrDateCur()
              << " Time=" << SecFromT0() - TimeSegm().CurBeginTime()
              << " (Id=" << mPrefixNameAppli << ")\n\n";
   aOfs.Ofs().close();
}


void cMMVII_Appli::LogCommandAbortOnError(std::string& aMessage)
{
   if (mFileLogTop == "")
      return;
   for (const auto& aLogName : {mFileLogTop, NameFileLog(false)})
   {
      cMMVII_Ofs  aOfs(aLogName,eFileModeOut::AppendText);
      aOfs.Ofs() << "  ABORT on error at : " <<  StrDateCur()  << " (Id=" << mPrefixNameAppli << ")\n";
      bool nl = true;
      for (const auto& c: aMessage)
      {
         if (nl)
            aOfs.Ofs() << "  > ";
         aOfs.Ofs() << c;
         nl = c == '\n';
      }
      aOfs.Ofs() << std::endl;
      aOfs.Ofs().close();
   }
}



static std::string JsonEscaped(const std::string& s)
{
    std::string res;

    for (const auto& c : s) {
        switch (c) {
        case '\b' : res += "\\b"; break;
        case '\f' : res += "\\f"; break;
        case '\n' : res += "\\n"; break;
        case '\r' : res += "\\r"; break;
        case '\t' : res += "\\t"; break;
        case '"'  : res += "\\\""; break;
        case '\\' : res += "\\\\"; break;
        default   :
            if (c < ' ') {
                std::stringstream ss;
                ss << std::hex << std::setw(4) << std::setfill('0') << static_cast<unsigned>(c);
                res += "\\u" + ss.str();
            } else {
                res += c;
            }
        }
    }
    return res;
}


/**  Is a semantic published in the generated specifications ? Those printed by the help, plus
     the ones the bash completion needs although the help deliberately hides them.
*/
static bool IsSemanticInSpec(const eTA2007 & aType)
{
    return    (aType < eTA2007::AddCom)
           || (aType == eTA2007::XmlOfTopTag)
           || (aType == eTA2007::CanRepeat);   // tells the completion the singleton form is allowed
}

static void AppendFieldSemantics
(
    std::string & aJson,
    const cSpecOneArg2007& aArg,
    const std::string & anIndent
)
{
    std::vector<std::string> aSemanticNames;
    std::vector<std::string> anAllowed;
    std::string aRange;
    std::string aVectorSize;
    bool hasDefault = false;

    for (const auto & aSemantic : aArg.SemPL())
    {
        if (IsSemanticInSpec(aSemantic.Type()))
            aSemanticNames.push_back(E2Str(aSemantic.Type()));
        if (aSemantic.Type() == eTA2007::AllowedValues)
            FromS(aSemantic.Aux(),anAllowed);
        if (aSemantic.Type() == eTA2007::Range)
            aRange = aSemantic.Aux();
        if (aSemantic.Type() == eTA2007::ISizeV)
            aVectorSize = aSemantic.Aux();
        if (aSemantic.Type() == eTA2007::HDV)
            hasDefault = true;
    }

    auto AppendStringArray = [&aJson,&anIndent]
    (
        const std::string & aName,
        const std::vector<std::string> & aValues
    )
    {
        if (aValues.empty())
            return;
        aJson += ",\n" + anIndent + "\"" + aName + "\": [";
        for (size_t aK=0 ; aK<aValues.size() ; ++aK)
        {
            if (aK != 0)
                aJson += ",";
            aJson += "\"" + JsonEscaped(aValues[aK]) + "\"";
        }
        aJson += "]";
    };

    AppendStringArray("semantic",aSemanticNames);
    AppendStringArray("allowed",anAllowed);
    if (!aRange.empty())
        aJson += ",\n" + anIndent + "\"range\": \"" + JsonEscaped(aRange) + "\"";
    if (!aVectorSize.empty())
        aJson += ",\n" + anIndent + "\"vsize\": \"" + JsonEscaped(aVectorSize) + "\"";
    if (hasDefault)
        aJson += ",\n" + anIndent + "\"default\": \"" + JsonEscaped(aArg.DefaultNameValue()) + "\"";
    if (aArg.Com().size())
        aJson  +=  ",\n" + anIndent + "\"comment\": \"" + JsonEscaped(aArg.Com()) + "\"";

}

static void AppendStructFields
(
    std::string & aJson,
    const tVecArg2007 & aFields,
    const std::string & anIndent
)
{
    if (aFields.empty())
        return;

    aJson += ",\n" + anIndent + "\"fields\": [";
    for (size_t aK=0 ; aK<aFields.size() ; ++aK)
    {
        const auto & aField = aFields[aK];
        if (aK != 0)
            aJson += ",";
        aJson += "\n" + anIndent + "  {\n";
        aJson += anIndent + "    \"name\": \"" + JsonEscaped(aField->Name()) + "\",\n";
        aJson += anIndent + "    \"type\": \"" + JsonEscaped(aField->NameType()) + "\"";
        if (aField->IsVector())
            aJson += ",\n" + anIndent + "    \"isVector\": true";
        AppendFieldSemantics(aJson,*aField,anIndent+"    ");
        AppendStructFields(aJson,aField->StructFields(),anIndent+"    ");
        aJson += "\n" + anIndent + "  }";
    }
    aJson += "\n" + anIndent + "]";
}

void cMMVII_Appli::GenerateOneArgSpec(cCollecSpecArg2007& aSpecArgs, const std::string& aSpecName, bool aOptional, cGenArgsSpecContext *aArgsSpec)
{
    if (aOptional)
        aArgsSpec->jsonSpec += "      \"optional\": [";
    else
        aArgsSpec->jsonSpec += "      \"mandatory\": [";

    int num = 1;
    for (const auto & aArg : aSpecArgs.Vec())
    {
        if (aArg->HasType(eTA2007::Internal))
            continue;

        if (num != 1)
            aArgsSpec->jsonSpec +=  ",";

        // semantic checks
        std::string argName;
        if (aOptional)
            argName = aArg->Name();
        else
            argName = "obl #" + std::to_string(num);
        num++;

        std::string fileType,dirType;
        bool hasMPF = false;
        for (const auto& a : aArg->SemPL()) {
            if (aArgsSpec->fileTypes.find(a.Type()) != aArgsSpec->fileTypes.end()) {
                if (fileType.length() != 0)
                   aArgsSpec->errors += "WARNING: " + aSpecName + ": " + argName + ": has " + fileType + " and " + E2Str(a.Type()) + " file semantic.\n";
                fileType = E2Str(a.Type());
            }
            if (std::find(aArgsSpec->prjSubDirList.begin(), aArgsSpec->prjSubDirList.end(),a.Type()) != aArgsSpec->prjSubDirList.end()) {
                if (dirType.length() != 0)
                    aArgsSpec->errors += "WARNING: " + aSpecName + ": " + argName + ": has " + dirType + " and " + E2Str(a.Type()) + " dir semantic.\n";
                dirType = E2Str(a.Type());
            }
            if (a.Type() == eTA2007::MPatFile)
            hasMPF = true;
        }
        if (fileType.length() != 0 && dirType.length() != 0)
            aArgsSpec->errors += "WARNING: " + aSpecName + ": " + argName + ": has " + dirType + " and " + fileType + " semantics.\n";

        if (aArg->IsVector()  && !aArg->HasType(eTA2007::ISizeV))
            aArgsSpec->errors += "WARNING: " + aSpecName + ": " + argName + ": is a vector with no ISizeV semantic.\n";
        if (aArg->HasType(eTA2007::FileDirProj) && fileType.length() == 0 && !hasMPF)
            aArgsSpec->errors += "WARNING: " + aSpecName + ": " + argName + ": has FileDirProj semantic with no File type semantic.\n";
#if 0
// if no Input/Output/OptionalExist, assume Input
        bool hasFileInOut = Arg->HasType(eTA2007::Input) || Arg->HasType(eTA2007::Output) || Arg->HasType(eTA2007::OptionalExist);
        if ( ! hasFileInOut && fileType.length() != 0)
            aArgsSpec->errors += "WARNING: " + aSpecName + ": " + argName + ": type " + fileType + ": Missing [Input|Output|OptionalExist] semantic.\n";
        if ( ! hasFileInOut && dirType.length() != 0)
            aArgsSpec->errors += "WARNING: " + aSpecName + ": " + argName + ": type " + dirType + ": Missing [Input|Output|OptionalExist] semantic.\n";
#endif
        // end of checks

        std::vector<std::string> semantic;
        std::vector<std::string> allowed;
        std::string range;
        std::string vectorSize;
        for (const auto& a : aArg->SemPL()) {
            if (IsSemanticInSpec(a.Type())) {
                semantic.push_back(E2Str(a.Type()));
            }
            if (a.Type() == eTA2007::AllowedValues) {
                FromS(a.Aux(),allowed);
            }
            if (a.Type() == eTA2007::Range) {
                range = a.Aux();
            }
            if (a.Type() == eTA2007::ISizeV) {
                vectorSize = a.Aux();
            }
        }
        aArgsSpec->jsonSpec +=  "\n        {\n";
        if (aOptional) {
            std::string level = aArg->HasType(eTA2007::Global) ? "global" : aArg->HasType(eTA2007::Tuning) ? "tuning" : "normal";
            aArgsSpec->jsonSpec +=  "            \"name\": \"" + JsonEscaped(aArg->Name()) + "\",\n";
            aArgsSpec->jsonSpec +=  "            \"level\": \"" + level + "\",\n";
        }
        aArgsSpec->jsonSpec +=  "            \"type\": \"" + JsonEscaped(aArg->NameType()) + "\"";
        if (semantic.size()) {
            aArgsSpec->jsonSpec +=  ",\n            \"semantic\": [";
            for (unsigned i=0; i<semantic.size(); i++) {
                if (i > 0)
                    aArgsSpec->jsonSpec +=  ",";
                aArgsSpec->jsonSpec +=  "\"" + semantic[i] + "\"";
            }
            aArgsSpec->jsonSpec +=  "]";
        }
        if (allowed.size()) {
            aArgsSpec->jsonSpec +=  ",\n            \"allowed\" : [";
            for (unsigned i=0; i<allowed.size(); i++) {
                if (i > 0)
                    aArgsSpec->jsonSpec +=  ",";
                aArgsSpec->jsonSpec +=  "\"" + allowed[i] + "\"";
            }
            aArgsSpec->jsonSpec +=  "]";
        }
        if (range.size())
            aArgsSpec->jsonSpec +=  ",\n            \"range\" : \"" + range + "\"";
        if (vectorSize.size())
            aArgsSpec->jsonSpec +=  ",\n            \"vsize\" : \"" + vectorSize + "\"";
        AppendStructFields(aArgsSpec->jsonSpec,aArg->StructFields(),"            ");
        if (aArg->HasType((eTA2007::HDV)))
            aArgsSpec->jsonSpec +=  ",\n            \"default\": \"" + JsonEscaped(aArg->DefaultNameValue()) + "\"";
        if (aArg->Com().size())
            aArgsSpec->jsonSpec +=  ",\n            \"comment\": \"" + JsonEscaped(aArg->Com()) + "\"";
        aArgsSpec->jsonSpec +=  "\n        }";
    }
    aArgsSpec->jsonSpec +=  "\n      ]";
}

template <typename VE>
static std::string enumsVectorToStr(const VE& aVe)
{
    std::string s="";

    for (const auto& e : aVe) {
        if (s != "") s += ",";
        s += "\"" + E2Str(e) + "\"";
    }
    return s;
}

void cMMVII_Appli::GenerateArgsSpec(cGenArgsSpecContext *aArgsSpec)
{
   aArgsSpec->jsonSpec += "    {\n";
   aArgsSpec->jsonSpec += "      \"name\": \"" + JsonEscaped(mSpecs.Name()) + "\",\n";

   aArgsSpec->jsonSpec += "      \"comment\": \"" + JsonEscaped(mSpecs.Comment()) + "\",\n";
   aArgsSpec->jsonSpec += "      \"source\": \"" + JsonEscaped(mSpecs.NameFile()) + "\",\n";
   aArgsSpec->jsonSpec += "      \"features\": [" + enumsVectorToStr(mSpecs.Features()) + "],\n";
   aArgsSpec->jsonSpec += "      \"inputs\": [" + enumsVectorToStr(mSpecs.VInputs()) + "],\n";
   aArgsSpec->jsonSpec += "      \"outputs\": [" + enumsVectorToStr(mSpecs.VOutputs()) + "],\n";

   std::string aErr;
   GenerateOneArgSpec(mArgObl,mSpecs.Name(),false, aArgsSpec);
   aArgsSpec->jsonSpec += ",\n";
   GenerateOneArgSpec(mArgFac,mSpecs.Name(),true, aArgsSpec);
   aArgsSpec->jsonSpec += "\n    }";
   if (aErr.size())
       aArgsSpec->errors += aErr + "\n";
}

    // ========== Help ============

void cMMVII_Appli::PrintAdditionnalComments(tPtrArg2007 anArg)
{
   if (mDoGlobHelp)
   {
      for (const auto  & aCom : anArg->AddComs())
      {
          HelpOut() << "    - " << aCom << "\n";
      }
   }
}

static void PrintStructuredFields4Help
(
   cMultipleOfs & anOut,
   const tVecArg2007 & aFields
)
{
   anOut << "[";
   for (size_t aK=0 ; aK<aFields.size() ; ++aK)
   {
      if (aK != 0)
         anOut << ",";
      const auto & aField = aFields[aK];
      const bool isOptional = (!aField->Name().empty()) && (aField->Name().back()=='?');
      const size_t aNameSize = aField->Name().size() - (isOptional ? 1 : 0);
      anOut << Color::argument << aField->Name().substr(0,aNameSize) << Color::end;
      if (isOptional)
         anOut << Color::warning << "?" << Color::end;
      if (!aField->StructFields().empty())
      {
         anOut << ":";
         PrintStructuredFields4Help(anOut,aField->StructFields());
      }
   }
   anOut << "]";
}

static void PrintStructuredFieldsComment4Help
(
   cMultipleOfs & anOut,
   const tPtrArg2007 & anArg
)
{
   if (anArg->StructFields().empty())
      return;
   anOut << "    - " << Color::title << "Fields=" << Color::end;
   PrintStructuredFields4Help(anOut,anArg->StructFields());
   anOut << "\n";
}

void cMMVII_Appli::SectionHelp(const std::string & aNameSec)
{
    HelpOut() << "\n";
    HelpOut() << Color::title << " == " << aNameSec << " : ==\n" << Color::end;

}

void cMMVII_Appli::GenerateHelp()
{
   HelpOut() << "\n";

   HelpOut() << Color::title;
   HelpOut() << "**********************************\n";
   HelpOut() << "*   Help project 2007/MMVII      *\n";
   HelpOut() << "**********************************\n";
   HelpOut() << Color::end;

   HelpOut() << "\n";
   HelpOut() << Color::title << "  For command : " << Color::command << mSpecs.Name() << Color::end << " \n";
   HelpOut() << "   => " << Color::descr << mSpecs.Comment() << Color::end << "\n";

   if (mDoGlobHelp)
   {
       HelpOut() << "   => Srce code entry in :" << mSpecs.NameFile() << "\n";
   }

   SectionHelp("Mandatory unnamed args");

   for (const auto & Arg : mArgObl.Vec())
   {
       HelpOut() << "  * " << Arg->NameType() << Arg->Name4Help()  << " :: " << Color::descr << Arg->Com() << Color::end << "\n";
       PrintStructuredFieldsComment4Help(HelpOut(),Arg);
       PrintAdditionnalComments(Arg);
   }

   tNameSelector  aSelName =  AllocRegex(mPatHelp);

   SectionHelp("Optional named args");

   bool AlreadyGotGlobArg = false;
   for (const auto & Arg : mArgFac.Vec())
   {
       bool ArgIsInternal = Arg->HasType(eTA2007::Internal);
       bool ArgIsGlobal = Arg->HasType(eTA2007::Global);
       bool ArgIsTuning =  Arg->HasType(eTA2007::Tuning);
       bool ArgIsExtGlob =  Arg->HasType(eTA2007::ExternalCall);

       // The rule :
       //   - if ArgIsInternal : print if mDoInternalHelp (used for internal MMVII purpose)
       //   - if ArgIsGlobal   :  print if  mDoGlobHelp   (usefull but alwayse the same)
       //    - else print

       bool DoIt =     ((!ArgIsInternal) && (!ArgIsGlobal) && (!ArgIsTuning) && (!ArgIsExtGlob))
                    || (mDoGlobHelp && (!ArgIsInternal))
                    ||  mDoInternalHelp ;

       //if (ArgIsTuning && (!mDoGlobHelp))
       //    DoIt = false;

       if (DoIt)
       {
         if (Arg->HasHeadSep())
         {
             //  To have a separation between  header of commans and global MMVII header*
             // we print a new line the first time we enconter a global header
             if ((!AlreadyGotGlobArg) &&  Arg->GetHeadSep().GlobMMVII())
             {
               AlreadyGotGlobArg = true;
               HelpOut() << "\n";
             }
             std::string aDeco1 = "----------------";
             std::string aDeco2 = "===";
             Color aColSep = ArgIsExtGlob ? Color::warning  : Color::sub_title;

             HelpOut() << " " << Color::sub_title  << aDeco1 << aDeco2 << " ["
                        << aColSep
                        << (ArgIsExtGlob ? std::string("FOR EXTERNAL CALL") : std::string(""))
                        << Arg->GetHeadSep().GetComment()
                        << Color::sub_title
                       <<  "] " << aDeco2 << aDeco1 << Color::end << "\n" ;

         }
         HelpOut()  << "  * [" << Color::argument << Arg->Name() << Color::end << "] " << Arg->NameType() << Arg->Name4Help() << ": " ;

         if (ArgIsInternal)
         {
              HelpOut() << Color::warning  << "(!!== INTERNAL DONT USE DIRECTLY ==!!)" << Color::end ;
          }
          if (ArgIsTuning)
          {
               HelpOut() << Color::warning  << "(Tuning) " << Color::end ;
          }


          HelpOut()  << Color::descr <<  Arg->Com() << Color::end ;
          bool HasDefVal = Arg->HasType(eTA2007::HDV);
          if (HasDefVal)
          {
             HelpOut() << ", [Default="  << Color::descr << Arg->DefaultNameValue() << Color::end << "]";
          }

          HelpOut()  << "\n";
          PrintStructuredFieldsComment4Help(HelpOut(),Arg);
          PrintAdditionnalComments(Arg);

       }
   }


   std::string aPdfFile =  mDirHelpByCmd + mSpecs.Name() + ".pdf";

   if (ExistFile(aPdfFile))
   {
       //  StdOut()  << " PatH=" << mPatHelp << "\n";
       SectionHelp("Detailled help exist for this command in file");

       HelpOut()  << Color::descr << "       "  << aPdfFile << Color::end << "\n";

       std::string aPdfOpen = mParamProfile.Get("PdfOpen",std::string());
       //  StdOut() << "HHHHHhh " << aPdfOpen.has_value()  << " UN " << mParamProfile.mUserName << "\n";
       if (aPdfOpen.size() && (mPatHelp=="pdf"))
       {
           cParamCallSys aCom(aPdfOpen,aPdfFile);
           int aResult = aCom.Execute(true);
//           int aResult = system(aCom.Com().c_str());
           if (aResult!= EXIT_SUCCESS)
           {
               StdOut() << "Can't run command : '" << aCom.Com() << "'\n";
           }
       }
   }

   // print samples of "good" uses
   std::vector<cOneHelpSampleCmp> aVSample = Samples ();
   if (! aVSample.empty())
   {
       SectionHelp("Examples of use");

       for (const auto & aSample : aVSample)
       {
           if (aSample.mIsHeader)
               HelpOut() << Color::sub_title << "  --- " <<  aSample.mCmd  << "---"<<  Color::end << "\n";
           else
               HelpOut() << "   - " <<  aSample.mCmd  << "\n";
           for (const auto & aCom : aSample.mVComs)
               HelpOut() << "      * " <<  Color::descr << aCom << Color::end << "\n";

       }
   }

}

void cMMVII_Appli::ShowAllParams()
{
    StdOut()  << "=================== PARAM AFTER FULL INIT ============== " << std::endl;
    for (auto & Arg : mArgFac.Vec())
    {
        if (( IsInit(Arg->AdrParam()) ||  Arg->HasType(eTA2007::HDV)) &&  (!Arg->HasType(eTA2007::Global)) )
        {
            StdOut() << " * " <<  Arg->Name() << "=" <<  Arg->DefaultNameValue() << std::endl;
        }
    }
}


bool cMMVII_Appli::ModeHelp() const
{
   return mModeHelp;
}

bool cMMVII_Appli::ModeArgsSpec() const
{
   return mModeArgsSpec;
}

    // ========== Handling of Mains Sets

const tNameSet &  cMMVII_Appli::MainSet0() const { return MainSet(0); }
const tNameSet &  cMMVII_Appli::MainSet1() const { return MainSet(1); }
const tNameSet &  cMMVII_Appli::MainSet(int aK) const
{
   CheckRangeMainSet(aK);
   if (! mVMainSets.at(aK).IsInit())
   {
      MMVII_INTERNAL_ASSERT_always(false,"No mMainSet created for K="+ ToStr(aK));
   }
   return  mVMainSets.at(aK);
}
bool   cMMVII_Appli::AcceptEmptySet(int) const {return false;}

std::vector<std::string> cMMVII_Appli::VectMainSet(int aK) const
{
   return ToVect(MainSet(aK));
}

std::string  cMMVII_Appli::UniqueStr(int aK) const
{
    auto aV = VectMainSet(aK);
    MMVII_INTERNAL_ASSERT_always(aV.size()==1,"cMMVII_Appli::UniqueStr");

    return aV[0];
}



void cMMVII_Appli::CheckRangeMainSet(int aK) const
{
   if ((aK<0) || (aK>=NbMaxMainSets))
   {
      MMVII_INTERNAL_ASSERT_always(false,"CheckRangeMainSet, out for :" + ToStr(aK));
   }
}

    // ========== Handling of V1/V2 format for output =================

void cMMVII_Appli::SignalInputFormat(int aNumV)
{
   cMMVII_Appli & TheAp = CurrentAppli();
   if (aNumV==0)
   {
   }
   else if (aNumV==1)
   {
      TheAp.mHasInputV1 = true;
   }
   else if (aNumV==2)
   {
      TheAp.mHasInputV2 = true;
   }
   else
   {
      MMVII_INTERNAL_ASSERT_always(false,"Input version must be in {0,1,2}, got: "+ToStr(aNumV));
   }
}

// Necessary for forward use of cMMVII_Appli::OutV2Forma
bool GlobOutV2Format() { return cMMVII_Appli::OutV2Format(); }
bool   cMMVII_Appli::OutV2Format()
{
   const cMMVII_Appli & TheAp = CurrentAppli();
   // Priority to specified output if exist
   if (TheAp.mOutPutV2) return true;
   if (TheAp.mOutPutV1) return false;
   //  In input, set it, priority to V2
   if (TheAp.mHasInputV2) return true;
   if (TheAp.mHasInputV1) return false;
   // by default V2
   return true;
}

    // ========== Handling of global Appli =================

std::vector<cMMVII_Appli *>  cMMVII_Appli::TheStackAppli ;
int  cMMVII_Appli::TheNbCallInsideP=0;
bool  cMMVII_Appli::msInDstructor = false;
cMMVII_Appli & cMMVII_Appli::CurrentAppli()
{
  MMVII_INTERNAL_ASSERT_strong(ExistAppli(),"cMMVII_Appli not created");
  return *(TheStackAppli.back());
}
bool cMMVII_Appli::ExistAppli()
{
  return !TheStackAppli.empty();
}

bool UserIsMPD()
{
     return UCaseEqual(cMMVII_Appli::CurrentAppli().ProfileName() , "MPD");
}

    // ========== Random seed  =================

const int cMMVII_Appli::msDefSeedRand = 42;
int  cMMVII_Appli::SeedRandom()
{
    return ExistAppli() ?  CurrentAppli().mSeedRand  : msDefSeedRand;
}
int  cMMVII_Appli::DefSeedRand()
{
   return msDefSeedRand;
}

const cCollecSpecArg2007 &   cMMVII_Appli::ArgObl() const { return mArgObl; }
const cCollecSpecArg2007 &   cMMVII_Appli::ArgFac() const { return mArgFac; }


bool cMMVII_Appli::msWithWarning =  true;
bool cMMVII_Appli::WithWarnings() {return  msWithWarning;}

    // ========== Miscelaneous functions =================

void cMMVII_Appli::AssertInitParam() const
{
  MMVII_INTERNAL_ASSERT_always(mInitParamDone,"Init Param was forgotten");
}
bool  cMMVII_Appli::IsInit(const void * aPtr) const
{
    return  mSetInit.In(aPtr);
}
void cMMVII_Appli::SetVarInit(void * aPtr)
{
    mSetInit.Add(aPtr);
}

bool  cMMVII_Appli::IsInSpecObl(const void * aPtr)
{
    return  mSetVarsSpecObl.In(aPtr);
}
bool  cMMVII_Appli::IsInSpecFac(const void * aPtr)
{
    return  mSetVarsSpecFac.In(aPtr);
}

bool  cMMVII_Appli::IsInSpec(const void * aPtr)
{
    return IsInSpecObl(aPtr) || IsInSpecFac(aPtr);
}


void cMMVII_Appli::MMVII_WARNING(const std::string & aMes)
{
   StdOut() << "===================================================================" << std::endl;
   StdOut() <<  Color::warning << aMes << Color::end << std::endl;
   StdOut() << "===================================================================" << std::endl;
}

std::string cMMVII_Appli::mDirBinMMVII;
std::string cMMVII_Appli::mTmpDirTestMMVII;
std::string cMMVII_Appli::mInputDirTestMMVII;
std::string cMMVII_Appli::mTopDirMMVII;
std::string cMMVII_Appli::mFullBin;
std::string cMMVII_Appli::mDirTestMMVII;
std::string cMMVII_Appli::mDirRessourcesMMVII;
std::string cMMVII_Appli::mDirHelpByCmd;
std::string cMMVII_Appli::mDirLocalParameters;
std::string cMMVII_Appli::mDirMicMacv2;
std::string cMMVII_Appli::mVectNameDefSerial;
std::string cMMVII_Appli::mTaggedNameDefSerial;
std::string cMMVII_Appli::mMMV1Bin = "mm3d";

              // static Accessors
const std::string & cMMVII_Appli::TmpDirTestMMVII()
{
   //  Created on demand : it lives in the system temporary directory, so it may well
   //  not exist yet, and only the benches and TestRecall ever need it
   static bool aFirstCall = true;
   if (aFirstCall)
   {
      aFirstCall = false;
      CreateDirectories(mTmpDirTestMMVII);
   }
   return mTmpDirTestMMVII;
}
const std::string & cMMVII_Appli::InputDirTestMMVII() {return mInputDirTestMMVII;}
const std::string & cMMVII_Appli::TopDirMMVII()       {return mTopDirMMVII;}
const std::string & cMMVII_Appli::DirBinMMVII()       {return mDirBinMMVII; }
const std::string & cMMVII_Appli::FullBin()           {return mFullBin;}
const std::string & cMMVII_Appli::DirTestMMVII()      {return mDirTestMMVII;}
const std::string & cMMVII_Appli::MMV1Bin()           {return mMMV1Bin;}


const std::string & cMMVII_Appli::DirRessourcesMMVII()      {return mDirRessourcesMMVII;}
const std::string & cMMVII_Appli::DirLocalParameters()      {return mDirLocalParameters;}

              // Accessors
const std::string & cMMVII_Appli::DirProject() const  {return mDirProject;}
int cMMVII_Appli::NbProcAllowed () const {return mNbProcAllowed;}
const std::string & cMMVII_Appli::PrefixGMA () const {return mPrefixGMA;}
const std::string & cMMVII_Appli::Prefix_TIM_GMA () const {return mPrefix_TIM_GMA;}

std::string  cMMVII_Appli::DirTmpOfCmd(eModeCreateDir aMode) const
{
   std::string aRes = DirProject() + TmpMMVIIDirPrefix + mSpecs.Name() + StringDirSeparator();
   ActionDir(aRes,aMode);
   return aRes;
}
//  std::string  cMMVII_Appli::DirTmpOfProcess(eModeCreateDir) const;


void cMMVII_Appli::InitOutFromIn(std::string &aFileOut,const std::string& aFileIn)
{
   if (! IsInit(&aFileOut))
   {
      aFileOut = mDirProject + FileOfPath(aFileIn,false);
   }
   else
   {
      aFileOut = mDirProject + aFileOut;
   }
}

    // ==========  MMVII  Call MMVII =================

cColStrAObl& cMMVII_Appli::StrObl() {return mColStrAObl;}
cColStrAOpt& cMMVII_Appli::StrOpt() {return mColStrAOpt;}



cParamCallSys  cMMVII_Appli::StrCallMMVII
               (
                  int   aKthCall,
                  const cSpecMMVII_Appli & aCom2007,
                  const cColStrAObl& anAObl,
                  const cColStrAOpt& anAOpt,
                  const cColStrAOpt&  aSubst,
                  const std::string & aPatInit
               )
{
  cParamCallSys aRes(aCom2007,false);
  MMVII_INTERNAL_ASSERT_always(&anAObl==&mColStrAObl,"StrCallMMVII use StrObl() !!");
  MMVII_INTERNAL_ASSERT_always(&anAOpt==&mColStrAOpt,"StrCallMMVII use StrOpt() !!");

   // std::string aComGlob = mFullBin + " ";
   aRes.AddArgs(mFullBin);
   [[maybe_unused]] int aNbSubst=0;
   std::vector<bool>  aVUsedSubst(aSubst.V().size(),false);
/*
   cSpecMMVII_Appli*  aSpec = cSpecMMVII_Appli::SpecOfName(aCom2007,false); // false => dont accept no match
   if (! aSpec)  // Will see if we can di better, however SpecOfNam has generated error
      return "";
*/

   // Theoretically we can create the command  (dealing with unik msTheAppli before !) and check
   // the parameters, but it will be done in the call so maybe it's not worth the price ?

   // aComGlob += aCom2007.Name() + " ";
   aRes.AddArgs(aCom2007.Name());


   // Add mandatory args
   int aK=0;
   for (const auto & aStr : anAObl.V())
   {
       std::string aStrK = ToStr(aK);
       std::string aVal = aStr;
       // See if there is a subst for arg K
       int aKSubst=0;
       for (const auto & aPSubst :  aSubst.V())
       {
           if (aPSubst.first==aStrK)
           {
              MMVII_INTERNAL_ASSERT_always(aVal==aStr,"Multiple KSubst in StrCallMMVII ");
              aVal = aPSubst.second;
              aNbSubst++;
              aVUsedSubst[aKSubst] = true;
           }
           aKSubst++;
       }
       aRes.AddArgs(aVal);
       aK++;
   }

   // Add optionnal args
   for (const auto & aPOpt : anAOpt.V())
   {
       // Special case, it may have be add by the auto recal process , but it will be handled separately
       if (
                  (aPOpt.first != GIP_LevCall)
               && (aPOpt.first != GIP_PGMA)
               && (aPOpt.first!=  GIP_TIM_GMA)
               && (aPOpt.first != GIP_DirProjGMA)
               && (aPOpt.first!=  GOP_WW)
               && (aPOpt.first!=  GIP_KthCall)
               && (aPOpt.first!=  GIP_PatternGMA)
          )
       {
          std::string aVal = aPOpt.second;
          int aKSubst=0;
          for (const auto & aPSubst :  aSubst.V())
          {
              if (aPSubst.first==aPOpt.first)
              {
                 MMVII_INTERNAL_ASSERT_always(aVal==aPOpt.second,"Multiple Opt-Subst in StrCallMMVII ");
                 aVal = aPSubst.second;
                 aNbSubst++;
                 aVUsedSubst[aKSubst] = true;
              }
              aKSubst++;
          }
          aRes.AddArgs(aPOpt.first + "=" + aVal);
       }
   }
   // MMVII_INTERNAL_ASSERT_always(aNbSubst==(int)aSubst.V().size(),"Impossible Subst in StrCallMMVII ");

   // Take into account the call level which must increase
   // aComGlob += GIP_LevCall + "=" + ToStr(mLevelCall+1);
   aRes.AddArgs(GIP_LevCall + "=" + ToStr(mLevelCall+1));
   aRes.AddArgs(GIP_PGMA + "=" + mPrefixGMA);
   aRes.AddArgs(GIP_TIM_GMA + "=" + mPrefix_TIM_GMA);
   aRes.AddArgs(GIP_DirProjGMA + "=" + mDirProjGMA);
   aRes.AddArgs(GOP_WW + "=" +  ToStr(WithWarnings()));
   aRes.AddArgs(GIP_KthCall + "=" +  ToStr(aKthCall));

   if (aPatInit !="")
   {
        aRes.AddArgs(GIP_PatternGMA + "=" +  aPatInit);
   }

   // If no substitution, it means it was to be added simply
   int aKSubst=0;
   for (const auto & aPSubst :  aSubst.V())
   {
      if (!aVUsedSubst[aKSubst])
      {
         aRes.AddArgs(aPSubst.first + "=" + aPSubst.second);
      }
      aKSubst++;
   }

   mColStrAObl.clear();
   mColStrAOpt.clear();
   return aRes;
}

std::list<cParamCallSys>  cMMVII_Appli::ListStrCallMMVII
                        (
                              const cSpecMMVII_Appli & aCom2007,const cColStrAObl& anAObl,const cColStrAOpt& anAOpt,
                              const std::string & aNameOpt  , const std::vector<std::string> &  aLVals
                        )
{
    std::list<cParamCallSys> aRes;

    int aKthCall=0;
    for (const auto & aVal : aLVals)
    {
       cColStrAOpt  aNewSubst;
       aNewSubst << t2S(aNameOpt,aVal);
       aRes.push_back(StrCallMMVII(aKthCall,aCom2007,anAObl,anAOpt,aNewSubst));
       aKthCall++;
    }

    return aRes;
}

int cMMVII_Appli::ExtSysCall(const cParamCallSys & aCom, bool SVP)
{
   std::string aName  = NameFileLog(false);
   {
      cMMVII_Ofs  aOfs(aName, eFileModeOut::AppendText);
      aOfs.Ofs() << "  ---   begining at : " <<  StrDateCur() << "\n";
      aOfs.Ofs() << "        ExtCom : [" <<  aCom.Com() << "]\n";
      aOfs.Ofs().close();
   }
   int aResult = GlobSysCall(aCom,SVP);
   {
      cMMVII_Ofs  aOfs(aName, eFileModeOut::AppendText);
      aOfs.Ofs() << "  ---   ending at : " <<  StrDateCur() << "\n\n";
      aOfs.Ofs().close();
   }
   return aResult;
}



int  cMMVII_Appli::ExeCallMMVII
     (
         const cSpecMMVII_Appli&  aCom2007,
         const cColStrAObl& anAObl,
         const cColStrAOpt& anAOpt
      )
{

    cParamCallSys aComGlob = StrCallMMVII(0,aCom2007,anAObl,anAOpt);

    int aRes =   GlobSysCall(aComGlob,false);


    return aRes;
}

int cMMVII_Appli::ExeComSerial(const std::list<cParamCallSys> & aL, bool forceExternal)
{
    for (const auto & aPCS : aL)
    {
        int aRes = aPCS.Execute(forceExternal);
        if (aRes != EXIT_SUCCESS)
        {
            MMVII_INTERNAL_ASSERT_always(false,"Error in serial com");
            return aRes;
        }
    }
    return EXIT_SUCCESS;
}

int  cMMVII_Appli::ExeOnePackComParal(const std::list<cParamCallSys> & aLCom,bool Silence)
{
   if (aLCom.empty()) return EXIT_SUCCESS;
   std::string aNameMk = "MkFile_" + mPrefixNameAppli ;

   std::string aName  = NameFileLog(false);
   {
      cMMVII_Ofs  aOfs(aName, eFileModeOut::AppendText);
      aOfs.Ofs() <<  "<<=============== Execute " << aLCom.size() << " in paral" << "\n";
      for (const auto & aCom : aLCom)
          aOfs.Ofs() <<  "   Com=" << aCom.Com() << "\n";
      aOfs.Ofs().close();
   }

   int aResult =  GlobParalSysCallByMkF(aNameMk,aLCom,mNbProcAllowed,false,Silence);
   {
      cMMVII_Ofs  aOfs(aName, eFileModeOut::AppendText);
      if (aResult == EXIT_SUCCESS)
         aOfs.Ofs() <<  ">>======== Done correctly paral in ===== \n";
      else
         aOfs.Ofs() <<  "!!!!!!!!!!!!  Failure in one of the commands !!!!!!!! \n";
      aOfs.Ofs().close();
   }
   return aResult;
}

int  cMMVII_Appli::ExeComParal(const std::list<cParamCallSys> & aGlobLCom,bool Silence)
{
    unsigned aNbMaxInFile =  round_up(mNbProcSystem * mMulNbInMk); // Size of allow task

    std::list<cParamCallSys> aSubList; // List that will contain a limited size of task

    for (const auto & aCom : aGlobLCom)
    {
        aSubList.push_back(aCom);
        if (aSubList.size() == aNbMaxInFile) // if we have reached the limit exec an clear
        {
            int aResult = ExeOnePackComParal(aSubList,Silence);
            if (aResult != EXIT_SUCCESS)
               return aResult;
            aSubList.clear();
        }
    }
    // It may remain some command
    return ExeOnePackComParal(aSubList,Silence);

    // return aResult;
}


void cMMVII_Appli::InitColFromVInit()
{
   mColStrAObl.clear();
   mColStrAOpt.clear();
   for (int aK=0; aK< (int)mArgObl.size() ; aK++)
   {
       mColStrAObl << mArgObl[aK]->Value();
   }

   for (int aK=0; aK< (int)mArgFac.size() ; aK++)
   {
      if ( mArgFac[aK]->NbMatch())
      {
          mColStrAOpt << t2S(mArgFac[aK]->Name(),mArgFac[aK]->Value());
      }
   }
}

std::list<cParamCallSys>  cMMVII_Appli::ListStrAutoRecallMMVII
                          (
                                const std::string & aNameOpt  ,
                                const std::vector<std::string> &  aLVals,
                                const cColStrAOpt &  aLSubstInit
                          )
{
    std::list<cParamCallSys> aRes;
    std::string aPatInit="";
    //  if mandatory arg we try to recover initial value of expanded pattern
    if( std::isdigit(aNameOpt[0]))
    {
        aPatInit =  mArgObl[cStrIO<int>::FromStr(aNameOpt)]->Value();
    }

    int aKthVal = 0;
    for (const auto & aVal : aLVals) // For each value to substitute/add
    {
         InitColFromVInit(); // mColStrAObl and mColStrAOpt contains copy  command line

         cColStrAOpt  aNewSubst(cExplicitCopy(),aLSubstInit);  // make copy of aLSubstInit as it is const
         aNewSubst << t2S(aNameOpt,aVal); // subsitute/add  aVal with "named" arg aVal
         aRes.push_back(StrCallMMVII(aKthVal,mSpecs,mColStrAObl,mColStrAOpt,aNewSubst,aPatInit));
         aKthVal++;
    }
    return aRes;
}

bool cMMVII_Appli::RunMultiSet(int aKParam,int aKSet,bool MkFSilence)
{
    std::vector<std::string> aVSetPluDir;
    {
       const std::vector<std::string> &  aVSetIm = VectMainSet(aKSet);
       for (const auto & aName : aVSetIm)
          aVSetPluDir.push_back(mDirProject + aName);
    }


    if (aVSetPluDir.size() != 1)  // Multiple image, run in parall
    {
         eTyModeRecall aMode = MkFSilence ?  eTyModeRecall::eTMR_ParallSilence  : eTyModeRecall::eTMR_Parall  ;
         ExeMultiAutoRecallMMVII(ToStr(aKParam),aVSetPluDir,cColStrAOpt::Empty, aMode); // Recall with substitute recall itself
         mResulMultiS = (aVSetPluDir.empty()) ? EXIT_FAILURE : EXIT_SUCCESS;
         mRMSWasUsed = true;
         return true;
    }

    // so that the pattern is defined with coherent value even if run with a single file
    if (mLevelCall==0)
       mPatternInitGMA = mArgObl[aKParam]->Value();

    mRMSWasUsed = false;
    return false;
}

int cMMVII_Appli::ResultMultiSet() const
{
   MMVII_INTERNAL_ASSERT_strong(mRMSWasUsed,"MultiSet not executed, ResultMultiSet required");

   return mResulMultiS;
}


void   cMMVII_Appli::ExeMultiAutoRecallMMVII
       (
           const std::string & aNameOpt  ,
           const std::vector<std::string> &  aLVals,
           const cColStrAOpt &  aLSubstInit,
           eTyModeRecall  aMode
       )
{
    std::list<cParamCallSys>  aLPCS = ListStrAutoRecallMMVII(aNameOpt,aLVals,aLSubstInit);
    switch (aMode) {
    case eTyModeRecall::eTMR_Parall:
         ExeComParal(aLPCS,false);
         break;
    case eTyModeRecall::eTMR_ParallSilence:
         ExeComParal(aLPCS,true);
         break;
    case eTyModeRecall::eTMR_Serial:
         ExeComSerial(aLPCS, true);
         break;
    case eTyModeRecall::eTMR_Inside:
         ExeComSerial(aLPCS, false);
         break;
    case eTyModeRecall::eNbVals:
         break;
    }
}

int   cMMVII_Appli::LevelCall() const { return mLevelCall; }
int   cMMVII_Appli::KthCall() const { return mKthCall; }

cParamCallSys cMMVII_Appli::CommandOfMain() const
{
    cParamCallSys aRes;
    for (const auto& aK: mArgv)
         aRes.AddArgs(aK);
    return aRes;
}

std::vector<cOneHelpSampleCmp>  cMMVII_Appli::Samples() const
{
    return {};
}

bool IsInit(const void * anAdr)
{
    return cMMVII_Appli::CurrentAppli().IsInit(anAdr);
}

int  cMMVII_Appli::ExeOnParsedBox()
{
    MMVII_INTERNAL_ERROR("Call to undefined method ExeOnParsedBox()");
    return EXIT_FAILURE;
}

/* ******************************************************* */
/*                                                         */
/*                    cOneHelpSampleCmp                    */
/*                                                         */
/* ******************************************************* */


cOneHelpSampleCmp::cOneHelpSampleCmp(const std::string & aCmd) :
    cOneHelpSampleCmp(aCmd,{})
{
}

cOneHelpSampleCmp::cOneHelpSampleCmp(const std::string & aCmd,const std::vector<std::string> & aVComs) :
    mIsHeader    (false),
    mCmd (aCmd),
    mVComs (aVComs)
{
}

cOneHelpSampleCmp cOneHelpSampleCmp::Header(const std::string & aCom)
{
    cOneHelpSampleCmp aRes(aCom);
    aRes.mIsHeader = true;
    return aRes;
}


/*
cOneHelpSampleCmp::cOneHelpSampleCmp(bool IsHeader,const std::string & aCmd) :
    cOneHelpSampleCmp(aCmd,{})

{
    mIsHeader = IsHeader;
}
*/


};

