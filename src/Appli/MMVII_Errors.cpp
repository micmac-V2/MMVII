#include "cMMVII_Appli.h"
#include "MMVII_ErrContext.h"


namespace MMVII
{

// Context stack of the calling thread (what the program is doing when an error is raised)
static std::vector<std::string> & ThreadErrStack()
{
    // Capacity reserved once, before any memory-state snapshot, so the memory checks never see a growth
    thread_local std::vector<std::string> aStack = [] { std::vector<std::string> aV; aV.reserve(32); return aV; }();
    return aStack;
}

cErrContext::cErrContext(const std::string & aWhat)
{
    ThreadErrStack().push_back(aWhat);
}

cErrContext::~cErrContext()
{
    ThreadErrStack().pop_back();
}

const std::vector<std::string> & cErrContext::Stack()
{
    return ThreadErrStack();
}

std::string ErrContextString()
{
    std::string aRes;
    for (const auto & aWhat : ThreadErrStack())
        aRes += (aRes.empty() ? "  While : " : "        > ") + aWhat + "\n";
    return aRes;
}

/**
     Default Error Function
*/
void Default_MMVII_Error(const std::string & aType,const std::string &  aMes,const char * aFile,int aLine)
{
    std::cout.flush();
    std::cerr.flush();
    StdOut().SetSilent(false);
    ErrOut().SetSilent(false);
    StdOut().flush();
    ErrOut() << "\n\n ######################################""\n" << std::endl;
    // User error : reference of the error, no source location. Internal error : source location kept.
    static const std::string aPrefUser = "UserEr:";
    std::string errorMsg;
    if (aType.compare(0,aPrefUser.size(),aPrefUser) == 0)
        errorMsg = "ERROR [" + aType.substr(aPrefUser.size()) + "]\n";
    else if (aType == "Internal Error")
        errorMsg = "INTERNAL ERROR (incoherence in MMVII, report the complete message)\n";
    else
        errorMsg = "ERROR [" + aType + "]\n";
    errorMsg +=  "  Cause : " + aMes + "\n";
    errorMsg +=  ErrContextString();
    if (aFile)
        errorMsg += "  At    : line " + std::to_string(aLine) + " of file "  + aFile  + "\n";
    ErrOut() << Color::error << errorMsg << Color::end;
    ErrOut().flush();

    cSpecMMVII_Appli::ShowCmdArgs();        // Writes to std::cerr, as the message above
    std::cout.flush();
    std::fflush(nullptr);                   // flush all open files

    //  Reporting an error must never be able to raise one: avoid recursion
    //  Deliberately not reset: this function never returns.
    static bool aInError = false;
    if (cMMVII_Appli::ExistAppli() && (! aInError))
    {
        aInError = true;
        cMMVII_Appli::CurrentAppli().LogCommandAbortOnError(errorMsg);
    }
    abort();
}


/// Initialize Error Handler
PtrMMVII_Error_Handler MMVVI_Error = Default_MMVII_Error;


/// Change Error Handler
void MMVII_SetErrorHandler(PtrMMVII_Error_Handler aHandler)
{
    MMVVI_Error = aHandler;
}

/// Restore to default error handler
void MMVII_RestoreDefaultHandle()
{
    MMVVI_Error = Default_MMVII_Error;
}




void MMVII_UserError(const eTyUEr & aRef,const std::string & aMes)
{
    MMVVI_Error
    (
        "UserEr:" +  E2Str(aRef),
        aMes,
        nullptr,
        -1
    );
}

void MMVII_UnclasseUsEr(const std::string & aMes)
{
    MMVII_UserError(eTyUEr::eUnClassedError,aMes);
}

/// Warning : temporary version
/** Will evolve significativelly as MMVII grows
*/
void cMMVII_Appli::Warning(const std::string & aMes,eTyW,int line,const std::string & File)
{
    ErrOut() << "WARNING : " << aMes << "\n";
}

void  ErrorWarnNone(eLevelCheck aLevel,const std::string & aMes)
{
      switch(aLevel)
      {
              case eLevelCheck::NoCheck : break;

              case eLevelCheck::Warning :
                   MMVII_DEV_WARNING(aMes);
              break;

              case eLevelCheck::Error :
                   MMVII_INTERNAL_ERROR(aMes);
              break;
      }
}

};

