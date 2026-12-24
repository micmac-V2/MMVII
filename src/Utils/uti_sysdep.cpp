#include "cMMVII_Appli.h"
#include "MMVII_Sys.h"
#include "MMVII_DeclareCste.h"
#include "MMVII_2Include_Serial_Tpl.h"

#include <filesystem>
#include <system_error>
#include <cstdlib>
#include <string>
#include <mutex>
#include <thread>
#include <atomic>
#include <deque>


#if   (THE_MACRO_MMVII_SYS==MMVII_SYS_L)  // Linux
#  include <unistd.h>
#  include <fcntl.h>
#elif (THE_MACRO_MMVII_SYS==MMVII_SYS_W)  // Windows
#  include <windows.h>
#  include <process.h>
#else  // Max OS X
#  include <unistd.h>
#  include <mach-o/dyld.h>
#endif

namespace fs = std::filesystem;

namespace MMVII
{
bool NeverHappens() {return false;}


cMMVII_Warning::cMMVII_Warning
(
        const eTyUEr & aType,
        bool isUser,
        const std::string & aMes,
        int aLine,
        const std::string &  aFile
) :
   mType    (aType),
   mUser    (isUser),
   mCpt     (0),
   mMes     (aMes),
   mLine    (aLine),
   mFile    (aFile)
{
}

cMMVII_Warning::~cMMVII_Warning()
{
    if (mCpt==0) return;
    // At this step ErrOut() may have be destroyed, use std::cerr directly
    if (! cMMVII_Appli::WithWarnings()) return;   // else the title was printed without any warning

    static bool First=true;
    if (First)
    {
        std::cerr << "\n";
        std::cerr << " -------------- THERE WERE WARNINGS -----------  : \n\n";
        First=false;
    }
    if (mUser)
    {
        std::cerr <<  " ### USER ##";
    }
    else
    {
        std::cerr <<  " - INTERNAL -";
    }
    std::cerr << "  Type=" << E2Str(mType);
    std::cerr << "   Nb Warning "<< mCpt << ", for :[" << mMes<<"]\n";
}

void cMMVII_Warning::Activate()
{
   mCpt++;

   if (mCpt!=1)
      return;
   if (cMMVII_Appli::WithWarnings())
   {
       ErrOut() << Color::warning << "   - MMVII Warning at line " << Color::end << mLine << " of " << mFile << std::endl;
       ErrOut() << Color::warning << "   - " << mMes <<  Color::end << std::endl;
   }
}



/*
typedef std::pair<int,std::string> tLFile;
void MMVII_Warning(const std::string & aMes,int aLine,const std::string &  aFile)
{
    tLFile aLF(aLine,aFile);
    static std::set<
}
*/


int GlobSysCall(const cParamCallSys & aCom, bool SVP)
{
   int aResult = system(aCom.Com().c_str());
   if (aResult != EXIT_SUCCESS)
   {
      MMVII_INTERNAL_ASSERT_always(SVP,"Syscall for ["+aCom.Com()+"]");
   }
   return aResult;
}

class cMMVIIMultiProcess
{
public:
    cMMVIIMultiProcess() {}
    int Exec(const std::list<cParamCallSys> & aListCom,int aNbProcess,bool SVP,bool Silence)
    {
      for (const auto& aCom : aListCom)
             mQueueCom.push_back(aCom.Com());
      StdOut().flush();
      std::cerr.flush();
      mError = 0;
      std::vector<std::thread> aThreadList;
      for (int i = 0; i < aNbProcess; ++i)
          aThreadList.emplace_back(std::thread(&cMMVIIMultiProcess::ExecLoop, this, i, SVP, Silence));
      for (auto& t : aThreadList)
          t.join();
      return mError;
    }

private:
    void ExecLoop(int nThread, bool SVP, bool Silence)
    {
      while (true) {
          std::string aCom;
          {
              std::lock_guard<std::mutex> lock(mMutex_QueueCom);
              if (mQueueCom.empty() || mError)
                  return;
              aCom = mQueueCom.front();
              mQueueCom.pop_front();
          }
          if (! Silence)
          {
              std::lock_guard<std::mutex> lock(mMutex_cout);
              StdOut() << aCom << "\n";   // not std::cout: StdOut=NONE (and the Bench) must silence it
              StdOut().flush();
          }
          int aResult = system(aCom.c_str());
          if (aResult!= EXIT_SUCCESS)
          {
              mError = aResult;              // mError is shared std::atomic, will be /=0 if any thread doesn't return EXIT_SUCCESS
              MMVII_INTERNAL_ASSERT_always(SVP,"Syscall for ["+aCom+"]");  // May be not thread safe ...
          }
      }
    }

    std::deque<std::string> mQueueCom;
    std::atomic<int> mError;
    std::mutex mMutex_QueueCom;
    std::mutex mMutex_cout;
};


int GlobParalSysCallByMkF(const std::string & aNameMkF,const std::list<cParamCallSys> & aListCom,int aNbProcess,bool SVP,bool Silence)
{
   if (0 && UserIsMPD())
   {
       cMMVII_Ofs  aOfs(aNameMkF, eFileModeOut::CreateText);
       int aNumTask=0;
       std::string aStrAllTask = "all : ";
       for (const auto & aNameCom : aListCom)
       {
           std::string aNameTask = "Task_" + ToStr(aNumTask);
           aStrAllTask += BLANK  + aNameTask;
           aOfs.Ofs() << aNameTask << " :\n";
           aOfs.Ofs() << (Silence ? "\t@" : "\t") << aNameCom.Com() << "\n";
           aNumTask++;
       }
       aOfs.Ofs() << aStrAllTask << "\n";
       aOfs.Ofs() << "\t\n";
       aOfs.Ofs().close();
       std::string aCom = "make all -f "+ aNameMkF + " -j" + ToStr(aNbProcess) ;
       StdOut() << aCom << std::endl;
       int aRes= system(aCom.c_str());
       StdOut() << "KKKKKKKK " << aRes <<  std::endl;
       // getchar();
       RemoveFile(aNameMkF,SVP::Yes);
       return aRes;
   }
   else
   {
      cMMVIIMultiProcess e;
      return e.Exec(aListCom, aNbProcess, SVP, Silence);
   }
}



static fs::path MMVII_RawSelfExecName();


std::string MMVII_CanonicalRootDirFromExec()
{
   auto selfExec = MMVII_RawSelfExecName();
   if (selfExec.empty())
        MMVII_INTERNAL_ERROR("Can't find file name of this process !");
   return fs::canonical(selfExec).parent_path().parent_path().generic_string();
}

/**  Value of an environment variable required to locate the user profile.
     With SVP, an undefined variable gives an empty string instead of an error, so that a
     command can go on with its default values rather than being killed at startup.
*/
static std::string MMVII_RequiredEnv(const char * aName,bool aSVP)
{
    const char * aValue = std::getenv(aName);
    if ((aValue != nullptr) && (*aValue != '\0'))
       return aValue;

    MMVII_INTERNAL_ASSERT_User
    (
        aSVP,
        eTyUEr::eUnClassedError,
        std::string("Environment variable ") + aName + " is required to locate the MMVII user profile"
    );
    return "";
}


#if   (THE_MACRO_MMVII_SYS==MMVII_SYS_L)
const std::string TheMMVII_SysName = "Gnu/Linux";
int mmvii_NbProcSys()
{
    return sysconf (_SC_NPROCESSORS_ONLN);
}
int mmvii_GetPId()
{
    return getpid();
}

static fs::path MMVII_RawSelfExecName()
{
    char buf[4096];

    *buf = 0;
    ssize_t result = readlink("/proc/self/exe", buf, sizeof(buf) - 1);
    if (result >= 0 && (size_t)result < sizeof(buf) - 1)
        buf[result] = 0;
    else
        buf[0] = 0;
    return fs::path(buf);
}

std::string MMVII_UserConfigDir(bool aSVP)
{
    const char * aXdgConfig = std::getenv("XDG_CONFIG_HOME");
    fs::path aConfigDir;
    if ((aXdgConfig != nullptr) && (*aXdgConfig != '\0') && fs::path(aXdgConfig).is_absolute())
        aConfigDir = aXdgConfig;
    else
    {
        const std::string aHome = MMVII_RequiredEnv("HOME",aSVP);
        if (aHome.empty())    //  only reachable with SVP, else the error was raised
           return "";
        aConfigDir = fs::path(aHome) / ".config";
    }
    return (aConfigDir / "MMVII").generic_string();
}

#elif (THE_MACRO_MMVII_SYS==MMVII_SYS_W)

const std::string TheMMVII_SysName = "Bill's shit";
int mmvii_NbProcSys()
{
    SYSTEM_INFO sysinfo;
    GetSystemInfo( &sysinfo );
    return sysinfo.dwNumberOfProcessors;
}
int mmvii_GetPId()
{
    return _getpid();
}


fs::path MMVII_RawSelfExecName()
{
    wchar_t buffer[MAX_PATH];
    *buffer = L'0';
    DWORD size = GetModuleFileNameW(nullptr, buffer,(DWORD)sizeof(buffer));
    if (size <0 || size == (DWORD)sizeof(buffer))
        *buffer = L'0';
    return fs::path(buffer);
}

std::string MMVII_UserConfigDir(bool aSVP)
{
    const std::string aAppData = MMVII_RequiredEnv("APPDATA",aSVP);
    if (aAppData.empty())    //  only reachable with SVP, else the error was raised
       return "";
    return (fs::path(aAppData) / "MMVII").generic_string();
}

#else

const std::string TheMMVII_SysName = "Steve's shit";
int mmvii_GetPId()
{
    return getpid();
}
int mmvii_NbProcSys()
{
    return sysconf(_SC_NPROCESSORS_ONLN);
}

fs::path MMVII_RawSelfExecName()
{
// Ch.M: Not tested
    fs::path path;

    uint32_t size = 0;
    _NSGetExecutablePath(nullptr, &size);
    char *buffer = new char[size + 1];
    if (_NSGetExecutablePath(buffer, &size) >= 0) {
        buffer[size] = '\0';
        path = buffer;
    }
    delete[] buffer;
    return path;
}

std::string MMVII_UserConfigDir(bool aSVP)
{
    const std::string aHome = MMVII_RequiredEnv("HOME",aSVP);
    if (aHome.empty())    //  only reachable with SVP, else the error was raised
       return "";
    return (fs::path(aHome) / "Library" / "Application Support" / "MMVII").generic_string();
}

#endif

/**  Standard temporary directory of the system : TMPDIR and its friends under unix,
     TMP/TEMP under windows, /tmp as a last resort. std::filesystem gives it portably,
     but its throwing overload would bypass the MMVII error handler, hence error_code.
     Degrades to the current directory rather than failing, as the user profile does.
*/
std::string MMVII_SysTempDir()
{
    std::error_code aEc;
    fs::path aDir = fs::temp_directory_path(aEc);
    if (aEc)
    {
        MMVII_USER_WARNING("No system temporary directory (" + aEc.message() + "), using the current one");
        aDir = ".";
    }
    return aDir.generic_string();
}

} // Namespace MMVII

