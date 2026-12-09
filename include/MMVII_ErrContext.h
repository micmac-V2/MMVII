#ifndef  _MMVII_ERRCONTEXT_H_
#define  _MMVII_ERRCONTEXT_H_

#include <string>
#include <vector>
#include <functional>

namespace MMVII
{

/**  Describes what the program is doing, so that an error raised deep inside can be reported with
     its high-level context (command, argument, project directory, image ...).

     RAII : the text is pushed on construction and popped on destruction. The stack is per thread.
     The text of the string form is built eagerly : use it at a coarse granularity (a command, an
     argument, a file). Inside a loop (a line of a file), use the lazy form with a lambda.
*/
class cErrContext
{
    public :
       explicit cErrContext(const std::string & aWhat);
       /// Lazy form : the text is computed only when an error is reported, so it is usable inside a loop
       explicit cErrContext(const std::function<std::string()> & aWhat);
       ~cErrContext();
       cErrContext(const cErrContext &) = delete;
       cErrContext & operator = (const cErrContext &) = delete;

       /// Current stack of the calling thread, from the most general to the most precise
       static std::vector<std::string> Stack();
};

/// Stack of the calling thread as text, one "While : ..." line per level, empty if none
std::string ErrContextString();

/// Full text of the report of an error (reference, cause, context, hint), as printed by the default handler
std::string MMVII_ErrorReport(const std::string & aType,const std::string & aMes,const char * aFile,int aLine);

/// In a user error message, the text after this marker is a hint specific to the site, shown on its own "Hint" line
#define MMVII_ERR_HINT "@@Hint: "

#define MMVII_ERR_CONTEXT_CAT2(a,b) a##b
#define MMVII_ERR_CONTEXT_CAT(a,b)  MMVII_ERR_CONTEXT_CAT2(a,b)
/// Declares a context valid until the end of the current scope
#define MMVII_ERR_CONTEXT(aWhat)  MMVII::cErrContext MMVII_ERR_CONTEXT_CAT(aErrContext_,__LINE__)(aWhat)

};

#endif  //  _MMVII_ERRCONTEXT_H_
