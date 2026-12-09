#include "cMMVII_Appli.h"
#include "MMVII_ErrContext.h"
#include "MMVII_Bench.h"
#include <fstream>


namespace MMVII
{

// One level of the context stack : an eager text, or a lazy one computed only when reported
struct cErrItem
{
    std::string                    mText;
    std::function<std::string()>   mLazy;
    std::string Text() const {return mLazy ? mLazy() : mText;}
};

// Context stack of the calling thread (what the program is doing when an error is raised)
static std::vector<cErrItem> & ThreadErrStack()
{
    // Capacity reserved once, before any memory-state snapshot, so the memory checks never see a growth
    thread_local std::vector<cErrItem> aStack = [] { std::vector<cErrItem> aV; aV.reserve(32); return aV; }();
    return aStack;
}

cErrContext::cErrContext(const std::string & aWhat)
{
    ThreadErrStack().push_back(cErrItem{aWhat,nullptr});
}

cErrContext::cErrContext(const std::function<std::string()> & aWhat)
{
    ThreadErrStack().push_back(cErrItem{"",aWhat});
}

cErrContext::~cErrContext()
{
    ThreadErrStack().pop_back();
}

std::vector<std::string> cErrContext::Stack()
{
    std::vector<std::string> aRes;
    for (const auto & anItem : ThreadErrStack())
        aRes.push_back(anItem.Text());
    return aRes;
}

std::string ErrContextString()
{
    std::string aRes;
    for (const auto & anItem : ThreadErrStack())
        aRes += (aRes.empty() ? "  While : " : "        > ") + anItem.Text() + "\n";
    return aRes;
}

/// Hint and documentation pointer of an error id, from the resource file ErrorHints.txt.
/** Plain std streams on purpose : reporting an error must never be able to raise one. Nothing is
    returned if the resource directory is not yet known or the file is absent. */
static void ErrorHintOfId(const std::string & aId,std::string & aHint,std::string & aDoc)
{
    const std::string & aDir = cMMVII_Appli::DirRessourcesMMVII();
    if (aDir.empty())
        return;
    std::ifstream aFile(aDir + "ErrorHints.txt");
    std::string aLine;
    while (std::getline(aFile,aLine))
    {
        size_t aPos = aLine.find(" : ");
        if (aLine.empty() || (aLine[0]=='#') || (aPos==std::string::npos))
            continue;
        const std::string aKey = aLine.substr(0,aPos);
        if (aKey==aId)
            aHint = aLine.substr(aPos+3);
        else if (aKey==aId+".doc")
            aDoc = aLine.substr(aPos+3);
    }
}

std::string MMVII_ErrorReport(const std::string & aType,const std::string & aMes,const char * aFile,int aLine)
{
    // User error : reference of the error, no source location. Internal error : source location kept.
    static const std::string aPrefUser = "UserEr:";
    std::string errorMsg;
    if (aType.compare(0,aPrefUser.size(),aPrefUser) == 0)
        errorMsg = "ERROR [" + aType.substr(aPrefUser.size()) + "]\n";
    else if (aType == "Internal Error")
        errorMsg = "INTERNAL ERROR (incoherence in MMVII, report the complete message)\n";
    else
        errorMsg = "ERROR [" + aType + "]\n";
    // The text after the marker is a hint specific to the site, the rest is the cause
    std::string aCause = aMes,aSiteHint;
    const std::string aMarker = MMVII_ERR_HINT;
    const size_t aPosHint = aMes.find(aMarker);
    if (aPosHint != std::string::npos)
    {
        aCause    = aMes.substr(0,aPosHint);
        aSiteHint = aMes.substr(aPosHint+aMarker.size());
    }
    errorMsg +=  "  Cause : " + aCause + "\n";
    errorMsg +=  ErrContextString();
    if (!aSiteHint.empty()) errorMsg += "  Hint  : " + aSiteHint + "\n";
    if (aType.compare(0,aPrefUser.size(),aPrefUser) == 0)
    {
        std::string aHint,aDoc;
        ErrorHintOfId(aType.substr(aPrefUser.size()),aHint,aDoc);
        if (!aHint.empty()) errorMsg += "  Hint  : " + aHint + "\n";
        if (!aDoc.empty())  errorMsg += "  Doc   : " + aDoc + "\n";
    }
    if (aFile)
        errorMsg += "  At    : line " + std::to_string(aLine) + " of file "  + aFile  + "\n";
    return errorMsg;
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
    std::string errorMsg = MMVII_ErrorReport(aType,aMes,aFile,aLine);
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


// ============================================================
//  BenchErrorReport : layout of the report, hints file
//  (a failing command cannot be run in process : the unwinding breaks the process bookkeeping)
// ============================================================

namespace {
bool BenchHasPart(const std::string & aReport,const std::string & aPart)
{
    return aReport.find(aPart) != std::string::npos;
}
}

void BenchErrorReport(cParamExeBench & aParam)
{
    if (! aParam.NewBench("ErrorReport")) return;

    // User error with a hint and a documentation pointer, contexts from the most general to the most precise
    {
        // the bench itself runs inside the command Bench : the stack is not empty
        MMVII_ERR_CONTEXT("bench level 1");
        MMVII_ERR_CONTEXT("bench level 2");
        // A message carrying a site hint is split into a cause and its own hint line
        const std::string aRepSite = MMVII_ErrorReport("UserEr:BadBool",std::string("bench cause") + MMVII_ERR_HINT + "bench site hint",nullptr,-1);
        MMVII_INTERNAL_ASSERT_bench(BenchHasPart(aRepSite,"\n  Cause : bench cause\n") && BenchHasPart(aRepSite,"\n  Hint  : bench site hint\n"),"ErrorReport : site hint");
        MMVII_INTERNAL_ASSERT_bench(! BenchHasPart(aRepSite,"@@"),"ErrorReport : site hint marker is not printed");
        const std::string aRep = MMVII_ErrorReport("UserEr:BadBool","bench cause",nullptr,-1);
        MMVII_INTERNAL_ASSERT_bench(aRep.compare(0,15,"ERROR [BadBool]")==0,"ErrorReport : reference");
        MMVII_INTERNAL_ASSERT_bench(BenchHasPart(aRep,"\n  Cause : bench cause\n"),"ErrorReport : cause");
        MMVII_INTERNAL_ASSERT_bench(BenchHasPart(aRep,"\n        > bench level 1\n        > bench level 2\n"),"ErrorReport : context");
        MMVII_INTERNAL_ASSERT_bench(BenchHasPart(aRep,"\n  Hint  : ") && BenchHasPart(aRep,"\n  Doc   : "),"ErrorReport : hint and documentation");
        MMVII_INTERNAL_ASSERT_bench(! BenchHasPart(aRep," At "),"ErrorReport : no source location for a user error");

        // A lazy context is computed only when the report is built
        int aNbEval = 0;
        {
            MMVII_ERR_CONTEXT([&]() {aNbEval++; return std::string("bench lazy level");});
            MMVII_INTERNAL_ASSERT_bench(aNbEval==0,"ErrorReport : lazy context evaluated too early");
            const std::string aRepLazy = MMVII_ErrorReport("UserEr:BadBool","bench cause",nullptr,-1);
            MMVII_INTERNAL_ASSERT_bench(BenchHasPart(aRepLazy,"\n        > bench lazy level\n") && (aNbEval==1),"ErrorReport : lazy context");
        }

        // No hint known for a non classified error, whatever the context
        const std::string aRep2 = MMVII_ErrorReport("UserEr:UnClassedError","bench cause",nullptr,-1);
        MMVII_INTERNAL_ASSERT_bench(! BenchHasPart(aRep2,"Hint"),"ErrorReport : no hint for an unclassed error");

        // An internal error keeps its source location and has no hint
        const std::string aRep3 = MMVII_ErrorReport("Internal Error","bench cause","BenchFile.cpp",123);
        MMVII_INTERNAL_ASSERT_bench(aRep3.compare(0,14,"INTERNAL ERROR")==0,"ErrorReport : internal error");
        MMVII_INTERNAL_ASSERT_bench(BenchHasPart(aRep3,"\n  At    : line 123 of file BenchFile.cpp\n"),"ErrorReport : location of an internal error");
        MMVII_INTERNAL_ASSERT_bench(! BenchHasPart(aRep3,"Hint"),"ErrorReport : internal error has no hint");
    }

    // Every reference of the hints file must be a real error reference (typo guard)
    {
        std::ifstream aFile(cMMVII_Appli::DirRessourcesMMVII() + "ErrorHints.txt");
        MMVII_INTERNAL_ASSERT_bench(aFile.good(),"ErrorReport : hints file not found");
        std::string aLine;
        int aNbEntry = 0;
        while (std::getline(aFile,aLine))
        {
            const size_t aPos = aLine.find(" : ");
            if (aLine.empty() || (aLine[0]=='#'))
                continue;
            MMVII_INTERNAL_ASSERT_bench(aPos!=std::string::npos,"ErrorReport : badly formed line in the hints file : " + aLine);
            std::string aKey = aLine.substr(0,aPos);
            if ((aKey.size()>4) && (aKey.compare(aKey.size()-4,4,".doc")==0))
                aKey = aKey.substr(0,aKey.size()-4);
            MMVII_INTERNAL_ASSERT_bench(Str2E<eTyUEr>(aKey,true)!=eTyUEr::eNbVals,"ErrorReport : unknown reference in the hints file : " + aKey);
            aNbEntry++;
        }
        MMVII_INTERNAL_ASSERT_bench(aNbEntry>10,"ErrorReport : hints file nearly empty");
    }

    aParam.EndBench();
}

};

