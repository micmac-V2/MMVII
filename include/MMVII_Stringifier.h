#ifndef  _MMVII_Stringifier_H_
#define  _MMVII_Stringifier_H_

#include "MMVII_memory.h"
#include "MMVII_Ptxd.h"
#include "MMVII_AllClassDeclare.h"
#include <sstream>
#include <functional>

namespace MMVII
{


/** \file MMVII_Stringifier.h
    \brief Interface for services related to read/write values

    It contains : (1) basic "Value <-> string" read write for atomic type
    (2) service for arg reading in MMVII applications
    (3) services for serialization
*/

template <class TypeEnum> class cEnumAttr;   ///< cEnumAttr<eTA2007> -> One "semantic" attribute of one specif
class  cSpecOneArg2007 ;  ///< The complete specif made of several tSemA2007
class cCollecSpecArg2007;
class cAr2007;             ///< Mother class of archive, do not need to export
class cAuxAr2007;          ///< Auxilary class, only neccessry

///  string<-->Value conversion
/**
    This class handle conversion (two way) between
    atomic type and string.  Contain only static members.
*/
class StrIOException : public std::runtime_error
{
    public :
        StrIOException(const std::string & aMes) : std::runtime_error(aMes) {}
};

void ExceptionOrError(bool ExceptionOnError, eTyUEr aType,
                      const std::string &aMes);

template <class Type, class Enable = void> class  cStrIO
{
    public :
       /// Atomic -> string
       static std::string ToStr(const Type &);
      /// String -> Atomic object
       static Type  FromStr(const std::string &, bool ExceptionOnError=false);
      /// Readable name for type
       static std::string msNameType();
};

/// Facilities when the type is well defined
template <class Type> std::string ToStr(const Type & aV) {return cStrIO<Type>::ToStr(aV);}
std::string ToStr(int aVal,int aSzMin);
std::string ToStrIntFixNbDigit(const std::string & aName,int aNbDigit);

bool IsStrInt(const std::string & aStr);


std::string FixDigToStr(double aSignedVal,int aNbDig); // Nb Dig after .
std::string FixDigToStr(double aSignedVal,int aNbDigBefore,int aNbDigAfter); // Nb Dig before and  after .
/// Work better ... ;-(((
std::string ClaudeToFixDigit(double aVal, int aNb);

/// Make a printinf "adapted" to residual, very quick & dirty 4 now, but at least isolate the process
std::string ResidualToStr(tREAL8 aRes);

// std::string  ToS_NbDigit(int aNb,int aNbDig,bool AcceptOverFlow=false); ///< To generate with a given number of digits



/** Do the test using only specialization ...
   Could make something generic with isstream, but remember it was tricky ...
*/

template <>  std::string cStrIO<bool>::ToStr(const bool & anI);
template <>  bool cStrIO<bool>::FromStr(const std::string & aStr, bool ExceptionOnError);
template <>  size_t cStrIO<size_t>::FromStr(const std::string & aStr, bool ExceptionOnError);
template <>  std::string cStrIO<int>::ToStr(const int & anI);
template <>  int cStrIO<int>::FromStr(const std::string & aStr, bool ExceptionOnError);
template <>  std::string cStrIO<double>::ToStr(const double & anI);
template <>  double cStrIO<double>::FromStr(const std::string & aStr, bool ExceptionOnError);
template <>  std::string cStrIO<std::string>::ToStr(const std::string & anI);
template <>  std::string cStrIO<std::string>::FromStr(const std::string & aStr, bool ExceptionOnError);
template <>  std::string cStrIO<char>::ToStr(const char & anI);
template <>  char cStrIO<char>::FromStr(const std::string & aStr, bool ExceptionOnError);
template <>  std::string cStrIO<void*>::ToStr(void* const & aPtr);

template <>  t2S cStrIO<t2S>::FromStr(const std::string & aStr, bool ExceptionOnError);
template <>  std::map<std::string,std::string> cStrIO<std::map<std::string,std::string>>::FromStr(const std::string & aStr, bool ExceptionOnError);



// is it a valid string-int, may be templatized , but not sure very curent use ..
bool  StringIsIntOk(const std::string & aStr);


/*
template <>  std::string cStrIO<cPt2dr>::ToStr(const cPt2dr & anI);
template <>  cPt2dr cStrIO<cPt2dr>::FromStr(const std::string & aStr);
template <>  std::string cStrIO<cPt2di>::ToStr(const cPt2di & anI);
template <>  cPt2di cStrIO<cPt2di>::FromStr(const std::string & aStr);
*/

/** These functions offer an"easy" interface to cStrIO, however I think
*    cStrIO is still usefull when type inference becomes too compliicated
*/
template  <class Type> std::string ToS(const Type & aV) {return cStrIO<Type>::ToStr(aV);}
template  <class Type> void FromS(const std::string & aStr,Type & aV) { aV= cStrIO<Type>::FromStr(aStr);}

/* ==================================== */
/*                                      */
/*         std::vector<T>               */
/*                                      */
/* ==================================== */

template <class Type>  std::string Vect2Str(const std::vector<Type>  & aV)
{
    std::string aRes = "[";
    char aSep='\0';
    // Not "const auto&": for std::vector<bool>, libc++ yields a proxy reference
    // (__bit_const_reference) rather than bool, so ToStr would be instantiated on
    // the proxy, for which no cStrIO exists -- a link error on macOS. Naming Type
    // keeps the element type on every standard library.
    for (const Type & aVal: aV) {
        if (aSep != '\0')
            aRes += aSep;
        aRes += ToStr(aVal);
        aSep = ',';
    }
    aRes += "]";
    return aRes;
}

void Str2VecAlgo(const std::string & aStrGlob, bool ExceptionOnError, const std::function<void(const std::string&, bool)>& f);

template <class Type>  std::vector<Type>
Str2Vec(const std::string & aStrGlob, bool ExceptionOnError=false)
{
    std::vector<Type> aRes;

    Str2VecAlgo(aStrGlob, ExceptionOnError, [&aRes](const std::string& aVal, bool ExceptionOnError){aRes.push_back(cStrIO<Type>::FromStr(aVal,ExceptionOnError));});
    return aRes;
}

template<typename T>
class cStrIO<std::vector<T>>
{
public:
    static std::string ToStr(const std::vector<T>  & aV)
    {
        return  Vect2Str(aV);
    }
    static std::vector<T> FromStr(const std::string & aStr, bool ExceptionOnError=false)
    {
        return Str2Vec<T>(aStr,ExceptionOnError);
    }
    static std::string msNameType() { return "vector<"  + cStrIO<T>::msNameType() + ">";}
};

std::vector<std::string> Str2VStr(const std::string & aS);


/*  ================================================== */
/*                                                     */
/*          MMVII ARGS                                 */
/*                                                     */
/*  ================================================== */

/// Semantic of cSpecOneArg2007
/**
   => generalized to templates as it will be usefull for different enums

   This "semantic" are usefull to have a finer process
   od the parameter in the global constructor. For example
   indicate that a parameter is  internal (dont show) or
   common to all command (show only when required).

   Many parameter are at a low level just string , those indicating
   pattern of file or those indicatif
*/

template <class TypeEnum> class cEnumAttr
{
   public :
      cEnumAttr(TypeEnum aType,const std::string & anAux);
      cEnumAttr(TypeEnum aType);

      TypeEnum Type()            const;  ///< Accessor
      const std::string & Aux() const;  ///< Accessor

    private :

      TypeEnum       mType;
      std::string    mAux;
};

///  Enum-String Property-liste (using the old fashioned LISP naming )
template <class TypeEnum> class cES_PropertyList
{
    public :
        typedef cEnumAttr<TypeEnum>     tOnePair;
        typedef std::vector<tOnePair>   tAllPairs;
        cES_PropertyList(const tAllPairs & aAllPairs);
        const tAllPairs & AllPairs() const;
    private :
        tAllPairs   mAllPairs;
};

typedef cES_PropertyList<eTA2007> tSemA2007PL;

/// Semantics attached to the preceding field in ARG2007_STRUCT_FIELDS
struct cArg2007FieldSemantics
{
    std::vector<tSemA2007> mValues;
};

inline cArg2007FieldSemantics FieldSem(eTA2007 aSemantic)
{
    return {{tSemA2007(aSemantic)}};
}

inline cArg2007FieldSemantics FieldSem(const tSemA2007 & aSemantic)
{
    return {{aSemantic}};
}

inline cArg2007FieldSemantics FieldSem(std::initializer_list<eTA2007> aSemantics)
{
    std::vector<tSemA2007> aResult;
    aResult.reserve(aSemantics.size());
    for (const auto & aSemantic : aSemantics)
        aResult.emplace_back(aSemantic);
    return {aResult};
}

inline cArg2007FieldSemantics FieldSem(std::initializer_list<tSemA2007> aSemantics)
{
    return {std::vector<tSemA2007>(aSemantics)};
}


// typedef cEnumAttr<eTA2007> tSemA2007;

/// Use  E2Str(const eTA2007 &) but filter to usefull, add Aux
std::string  Name4Help(const tSemA2007 & aSem) ;

/// Base class  to describe one paramater specification
/**  The job will be done by template inheriting classes
    who knows how to use a string for computing a value
*/
class cSpecOneArg2007;
typedef std::shared_ptr<cSpecOneArg2007>  tPtrArg2007;
typedef std::vector<tPtrArg2007>          tVecArg2007;


/** Class for storing the separator between section of args,
 *  can be used for specific separation like OriBundleAdj or geneal like Global/Internal ..
 *  For now only a string but may evolve  (add Origin?)
 */

class cHeaderSectionArg
{
      public :
         explicit cHeaderSectionArg(const std::string & aComment,bool GlobMMVII=false);
         const  std::string & GetComment() const; ///< Accessor
         bool    GlobMMVII() const;
      private :
        std::string  mComment;
        bool         mGlobMMVII;
};
typedef std::optional<cHeaderSectionArg> tOptHeadSA;


class  cSpecOneArg2007 : public cMemCheck
{
     public :
        typedef  tSemA2007PL::tAllPairs  tAllSemPL;

        /// Default empty semantique
        static const tAllSemPL   TheEmptySem;
        ///  Name + comment  + semantic
        cSpecOneArg2007(const std::string & aName,const std::string & aCom,const tAllSemPL & = TheEmptySem);
        virtual ~cSpecOneArg2007(); ///< There is already virtual method, so why not add it

        /// Memoize then call type specific V_InitParam
        void InitParam(const std::string & aStr, bool aFirstInit) ;
        virtual void * AdrParam() = 0;    ///< cast to void * of typed adress, used by Application know if init
        virtual std::string NameType() const = 0;  ///< as int, bool, ....
        virtual std::string  DefaultNameValue() const = 0;  ///< Used to print def value

        virtual void  CheckSize(const std::string &) const = 0;  ///< Used to check size of vect from a parameter like "[4,6]"
        virtual bool IsVector() const = 0;                       ///< Used by MMVII_Appli::GenerateOneArgSpec
        virtual const tVecArg2007 & StructFields() const = 0;

        /// Does any of  mVSem contains aType
        bool HasType(const eTA2007 & aType,std::string * aValue=nullptr)            const;

        const tAllSemPL & SemPL() const;         ///< Accessor
        const std::string  & Name() const;  ///< Accessor
        const std::string  & Value() const;  ///< Accessor
        const std::string  & Com() const;   ///< Accessor
        int NbMatch () const;         ///< Accessor
        void IncrNbMatch() ;

        std::string  Name4Help() const;   ///< concat and format the different Name4Help of tVSem
        std::list<std::string>  AddComs() const;   ///< The list of additionnal commentary , e.q of type AddCom

        void ReInit(); /// The same may be used several with in process call, need initialize again

        // Used for structured args construction
        void AddSemantics(const tSemA2007PL& aSemPL);
        void SetComment(const std::string& aCom);
        void SetName(const std::string& aName);


        void SetHeadSep(const cHeaderSectionArg &); ///< Fix the heade (check done once)
        bool HasHeadSep() const; ///< Is  there a separator
        const cHeaderSectionArg&  GetHeadSep() const; ///< Accessor to separato (check was set)

        /// +- to value, but value do not work with vector create by CanRepeat
        virtual std::string NameVal() const  =0;

     private :
        ///  This action defined in heriting-template class initialize "real" the value from its string value
         virtual void V_InitParam(const std::string & aStr, bool aFirstInit) = 0;

         std::string     mValue;  ///< memorize Value used in init (command parameter)
         int             mNbMatch;  ///< Number of match, to generate error on multiple names
         std::string     mName; ///< Name for optionnal
         std::string     mCom;  ///< Comment for all
         tOptHeadSA      mHeadSep; ///< Possible header of separation

     protected:
         tSemA2007PL     mSemPL;    ///< Vector of semantic
};


/// Collection of arg spec
/**
    Class for representing the collections  of parameter specificification (mandatory/optional/global)
    This class is nothing more than a encapsultion of a vectot of cSpecOneArg2007*,  but it
    was easier for defining the "operator <<" and  controling the access
*/

class cCollecSpecArg2007
{
   public :
      friend class cMMVII_Appli; ///< only authorizd to construct
      friend void   Bench_0000_Param(class cParamExeBench & aParam); ///< authorized for bench
      size_t size() const;
      tPtrArg2007 operator [] (int) const;
      void clear() ;
      cCollecSpecArg2007 & operator << (tPtrArg2007 aVal);
      // cCollecSpecArg2007 & operator << (const std::string & aComment);
      cCollecSpecArg2007 & operator << (const cHeaderSectionArg& aComment);

      cCollecSpecArg2007 & operator << (cCollecSpecArg2007&);
      /// Check that no waiting header remains
      void CheckNoWaitingHeadSA() const;
       const      tVecArg2007 & Vec() const;

   private :
      tVecArg2007 & Vec();
      cCollecSpecArg2007(const cCollecSpecArg2007&) = delete;
      tVecArg2007  mV;
     // std::vector<std::pair<size_t,std::string> > mVComm; ///< comments inserted at a given position in mV
      cCollecSpecArg2007();
      /// Possible header SA that has been added to be put in next arg
      tOptHeadSA mWaitingHeadSA;
};


///  Two auxilary fonction to create easily cSpecOneArg2007 , one for mandatory
template <class Type> tPtrArg2007 Arg2007(Type &, const std::string & aCom, const cSpecOneArg2007::tAllSemPL & = cSpecOneArg2007::TheEmptySem);
///  One for optional args
template <class Type> tPtrArg2007 AOpt2007(Type &,const std::string & aName, const std::string & aCom,const std::vector<tSemA2007> & = cSpecOneArg2007::TheEmptySem);




/*  ================================================== */
/*                                                     */
/*          SERIALIZATION                              */
/*                                                     */
/*  ================================================== */

/** This class is used to embed the information necessary to a raw/hardcopy serialization */
class cRawData4Serial
{
     public :
        template <class Type> static cRawData4Serial Tpl(Type *Adr,int aNb)
        {
            return cRawData4Serial(Adr,aNb*sizeof(Type));
        }
        void * Adr() const;
        int   NbElem() const;
     private :
        cRawData4Serial(void * aAdr,int aNbElem);
        void * mAdr;
        int mNbElem;
};

// Base class of all archive class

/**
     Base class of all archive class;

     Adding a new kind of archive, essentially consist to indicate how to read/write atomic values.
    It is a bit more complicated with tagged format
*/


class cAr2007 : public cMemCheck
{
    public  :
         friend class cAuxAr2007;

         template <class Type,class TypeCast> inline void TplAddDataTermByCast (const cAuxAr2007& anOT,Type&  aValInit,TypeCast* UnUsed)
         {
                 // if it's a binary file, to optimize we make a raw read/write
              if (mBinary)
              {
                  cRawData4Serial aRDS = cRawData4Serial::Tpl(&aValInit,1);
                  RawAddDataTerm(aRDS);
              }
              else
              {
                  //  Else we make a cast of  the value
                   TypeCast aCast = aValInit;
                   RawAddDataTerm(aCast);
                   if (mInput)  // in read-mode we must transfert the casted read value
                      aValInit = aCast;
              }
         }

          /// default do nothing)
         virtual void AddComment(const std::string &);
         ///  Tagged File = xml Like, important for handling optionnal parameter
         bool  Tagged() const;
         ///  May be requirde by some  action (for ex, resizing before read)
         bool  Input() const;
         ///  May optimize the action, for example vector of num types
         bool Binary() const;
         ///  Specification archive need some trick action with containers
         bool  IsSpecif() const;
         ///  rare used, required in CSV to avoid duplication, default error
         virtual void SetSpecif(bool);
         /// rare used, required in CSV
         virtual void PutArchiveIn(std::vector<std::string> * aRes);
         /// Allow to  know by advance if next optionnal value is present, usefull with Xml
         /// Default return error
         virtual int NbNextOptional(const std::string &);
         virtual ~cAr2007();
         virtual void Separator(); /**< Used in final but non atomic type,
                                        for ex with Pt : in text separate x,y, in bin do nothing */
         virtual size_t HashKey() const;

      // Final atomic type for serialization
         virtual void RawAddDataTerm(int &    anI) =  0; ///< Heriting class descrine how they serialze int
         virtual void RawAddDataTerm(size_t &    anI) =  0; ///< Heriting class descrine how they serialze int
         virtual void RawAddDataTerm(double &    anI) =  0; ///< Heriting class descrine how they serialze double
         virtual void RawAddDataTerm(std::string &    anI) =  0; ///< Heriting class descrine how they serialze string
         virtual void RawAddDataTerm(cRawData4Serial  &    aRDS) =  0; ///< Heriting class descrine how they serialze string
                                                                       //

         virtual void OnBeginTab() {} /// Used in old json, probably will disapear
         virtual void OnEndTab() {} /// Used in old json, probably will disapear
         /**  Called when we add the size of vect/list, for compatibility, just add int whit tag Nb, can be overloaded
          * when "well parenthesis struct" is used to compute the size */
         virtual  void AddDataSizeCont(int & aNb,const cAuxAr2007 & anAux);

    protected  :
         cAr2007(bool InPut,bool Tagged,bool Binary);
         int   mLevel;
         bool  mInput;
         bool  mTagged;
         bool  mBinary;   //  != from tagged iw we implemant a pure txt format
         bool  mIsSpecif;   ///  special value for handling specificcation archive requirement
     private  :

         /// By default error, to redefine in hashing class
         /// This message is send before each data is serialized, tagged file put/read their opening tag here
         virtual void RawBeginName(const cAuxAr2007& anOT);
         /// This message is send each each data is serialized, tagged file put/read their closing tag here
         virtual void RawEndName(const cAuxAr2007& anOT);


      // Final non atomic type for serialization
};




/**
   The serialization "file" inherit from the mother class cAr2007. This
   class is accessible via the  the  cAuxAr2007 , the automitazation of
   calling level (usefull for example in XML pretty printing) is done by
   constructor and destructor of cAuxAr2007.
*/



class cAuxAr2007
{
     friend class cAr2007;
     public :
         /// No usefull copy constructor inhibit it
         cAuxAr2007 (const cAuxAr2007 &) = delete;
         /// Increase counter, send the  virtual message  of opening  tag
         cAuxAr2007 (const std::string & aName,cAr2007 &,eTAAr);
         /// Decrease counter, send the  virtual message  of closing  tag
         ~cAuxAr2007 ();
         ///  Just a more connvenient way to call
         cAuxAr2007 (const std::string & aName, const cAuxAr2007 &,eTAAr = eTAAr::eStd);

         const std::string  Name () const {return mName;}
         cAr2007 & Ar()             const {return mAr;}
         /// Call mAr, indique if for read or write
         bool Input() const;
         /// Call mAr, indicate if xml-like (more sophisticated optional handling)
         bool Tagged() const;
         /// Call mAr, return 0 or 1, indicating if next optionnal value is present
         int NbNextOptional(const std::string &) const;
         eTAAr  Type() const ; /// Accessor
         void  SetType(eTAAr) const;   ///  Not const in fact,  but must be called on const object ...
     private :
         const std::string  mName;
         cAr2007 & mAr;
         eTAAr     mType;
};

/// Create an archive structure, its type (xml, binary, text) is determined by extension, if aTypeS!=eNbVals it forces the type
 cAr2007* AllocArFromFile(const std::string & aName,bool Input,bool IsSpecif=false,eTypeSerial aTypeS=eTypeSerial::eNbVals);

 ///  Create an archive for storing specif
 cAr2007* AllocArSpecif(const std::string & aName);

/// Create an archive for hashing value
cAr2007* AllocArHashVal(bool ordered);
size_t  HashValFromAr(cAr2007&); /// defined only for Hash archive
                                 
// void AddComment(cAr2007 & anAr, const std::string & aString);
// void AddSeparator(cAr2007 & anAr);


/** Here are the atomic serialization function */

void AddData(const  cAuxAr2007 & anAux, bool  &  aVal); ///< for int
void AddData(const  cAuxAr2007 & anAux, int  &  aVal); ///< for int
void AddData(const  cAuxAr2007 & anAux, tINT1  &  aVal); ///< for unsigned short
void AddData(const  cAuxAr2007 & anAux, tU_INT1  &  aVal); ///< for unsigned short
void AddData(const  cAuxAr2007 & anAux, tINT2  &  aVal); ///< for unsigned short
void AddData(const  cAuxAr2007 & anAux, long  &  aVal); ///< for unsigned short

void AddData(const  cAuxAr2007 & anAux, tU_INT2  &  aVal); ///< for unsigned short
void AddData(const  cAuxAr2007 & anAux, tREAL4  &  aVal); ///< for unsigned short
void AddData(const  cAuxAr2007 & anAux, tREAL16  &  aVal); ///< for long double

void AddData(const  cAuxAr2007 & anAux, size_t  &  aVal); ///< for unsigned short
void AddData(const  cAuxAr2007 & anAux, double  &  aVal) ; ///< for double
void AddData(const  cAuxAr2007 & anAux, std::string  &  aVal) ; ///< for string
void AddData(const  cAuxAr2007 & anAux, tNamePair  &  aVal) ;  ///< for Pair of string
void AddData(const  cAuxAr2007 & anAux, cTripletName  &  aVal) ;  ///< for Pair of string
void AddData(const  cAuxAr2007 & anAux, tNameOCple  &  aVal) ;  ///< for Ordered Cple of string
void AddData(const  cAuxAr2007 & anAux, std::map<std::string,int>&  aVal) ;  ///<

template <class Type,int Dim> void AddData(const  cAuxAr2007 & anAux, cPtxd<Type,Dim>  &  aVal) ;  ///<for cPt2dr
template <class Type> void AddTabData(const  cAuxAr2007 & anAux, Type *  aVD,size_t aNbVal,eTAAr aTAAr= eTAAr::eFixTabNum);



/*
template <class Type> cRawData4Serial TplRawData4Serial(Type *Adr,int aNb)
{
   return cRawData4Serial(Adr,aNb*sizeof(Type));
}
*/

void AddData(const  cAuxAr2007 & anAux, cRawData4Serial  &  aVal); ///< for cRawData4Serial

/// Serialization for optional
// template <class Type> void AddOptData(const cAuxAr2007 & anAux,const std::string & aTag0,std::optional<Type> & aL);



/// By default no MMV1 save, def value is required for general template SaveInFile
template<class Type> void  MMv1_SaveInFile(const Type & aVal,const std::string & aName)
{
     // MMVII_INTERNAL_ASSERT_always(false,"No MMV1 save for " + std::string(typeid(Type).name()));
     MMVII_INTERNAL_ASSERT_always(false,"No MMV1 save for type" );
}

/// Specialisation for existing value : tNameRel
template<> void  MMv1_SaveInFile(const tNameRel & aVal,const std::string & aName);
/// Specialisation for existing value : tNameSet
template<> void  MMv1_SaveInFile(const tNameSet & aVal,const std::string & aName);

/// call static function of cMMVII_Appli, cannot make forward declaration of static function
bool GlobOutV2Format();

/// Indicate if a file is really XML, created by MMVII and containing the expected Tag
bool IsFileGivenTag(bool Is2007,const std::string & aName,const std::string & aTag);
/// Probably soon obsolete
bool IsXmlV1FileGivenTag(const std::string & aName,const std::string & aTag);


template <class Type> const std::string  & XMLTagSet();
template <> const std::string  &           XMLTagSet<std::string> ();
template <> const std::string  &           XMLTagSet<tNamePair>   ();

template <class Type> const std::string  & MMv1_XMLTagSet();
template <> const std::string  &           MMv1_XMLTagSet<std::string> ();
template <> const std::string  &           MMv1_XMLTagSet<tNamePair>   ();

///  temporary method while devloping the new methods
void TestGenericPARSE(const std::string& aName);


/*****************************************************************/


/*
The serialization could be genarlized to comparison, however I don think its usefull
to do it too generaly with only one serialization mechanism, the price would be :

   - some "lourdeur" in standard serialization, if we oblige to have two parameter identic
   - some time consuption in comparison if we oblige

So maybe later will add a cCmpSerializer package


class cCmpSerializer
{
     public :
         virtual bool Cmp(const double&, const double &) =0;
         virtual bool Cmp(const std::string &, const std::string  &) =0;

         bool Cmp(const cPt2dr &aP1, const cPtd2r  &aP2)
         {
              return Cmp(aP1.x(),aP1.y()) && Cmp(aP2.x()&&aP2.y());
         }
         virtual bool Cmp(const int& aV1, const int &aV2) {return Cmp(double(aV1),double(aV2));}
};
*/

template<class Type> inline Type GetV(std::istringstream & iss, const std::string& aSrcFile, int aSrcLine)
{
    Type aNum;
    iss >> aNum;
    if ( ! iss)
    {
       MMVII_UnclassifiedUsEr("Bad reading at line  " + std::to_string(aSrcLine+1)+ " of file [" + aSrcFile + "]. (rdstate=" + ToStr((size_t)iss.rdstate()) + ')');
    }
    return aNum;
}




};
#endif  //  _MMVII_Stringifier_H_
