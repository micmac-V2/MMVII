#include "MMVII_Linear2DFiltering.h"
#include "MMVII_Geom2D.h"
#include "HeatFilter1D.h"

// #include <Eigen/Dense>

namespace MMVII
{


// using namespace Claude_HeatFilter1D;

cIm1D<tREAL8> HeatFilter1D(const cDataIm1D<tREAL8>& aImIn,const cDataIm1D<tREAL8>& aImSigma,int aNbStep)
{
    // sig ^2 = 2 K T
    int aSz = aImIn.Sz();

    cIm1D<tREAL8>  aRes   (aSz);
    cIm1D<tREAL8> aImK (aSz);
    aImSigma.DupIn(aImK.DIm());
    tREAL8 * aKPtr = aImK.DIm().ExtractRawData1D();
    for (int aP=0 ; aP<aSz ; aP++ )
    {
        aKPtr[aP] = Square(aKPtr[aP])/(2*aNbStep);
    }

    typename cHeatFilter1D<tREAL8>::Params aParam;
    aParam.nbSteps = aNbStep;

    HeatFilter1DApply
    (
        aImIn.ExtractRawData1D(),
        aRes.DIm().ExtractRawData1D(),
        aKPtr,
        aSz,
        aParam
    );
    return aRes;
}



/// Sigma of convol sqrt(A^2+B^2)
double SomSigm(double  aS1,double aS2) {return sqrt(Square(aS1)+Square(aS2));}
/// "Inverse" of SomSigm  sqrt(A^2-B^2)
double DifSigm(double  aS1,double aS2)
{
   MMVII_INTERNAL_ASSERT_tiny(aS1>=aS2,"DifSigm");
   return sqrt(Square(aS1)-Square(aS2));
}



enum class eModeFiltrage
{
        eExp,      ///< MicMac-V1 format, can import Orient/Calib/
        eSq0,      ///< For example, not suppoted for now
        eSqAvg,    ///< For example, not suppoted for now
        eNbVals    ///< Tag for number of value
};

/** We use a class essentially to be able to use typedef, most method will be static */
template <class Type> class cLinearFilter
{
    public :
      // in comments, note @ for convolution
      typedef Type                                  tVal;
      typedef typename tNumTrait<Type>::tBase       tBase;
      typedef typename tNumTrait<Type>::tFloatAssoc tFl;

      static void FilterExp
                  (
                      bool Normalize,  // If true, limit size effect and Cste => Cste (else lowe close to border)
                      cDataIm2D<Type> &,
                      int aNbIter,
                      const cRect2 &,
                      const tFl &aFx,
                      const  tFl &aFy,
                      eModeFiltrage aMode =eModeFiltrage::eExp
                  );
};


/**
     Convolution of aLineIm in place by expononential filter "F^|x|", use a buffer
*/
template <class TBuf,class TIm,class TFact,class TyNorm> void
   OneLineFilterExp
   (
       int aNbIter,
       TBuf *aDBuf,
       TIm* aLineIm,
       TFact aFact,
       int anX0,
       int anX1,
       TyNorm * aDataNorm ,
       eModeFiltrage    aMode = eModeFiltrage::eExp
   )
{
   for (int aKIter=0 ; aKIter<aNbIter ; aKIter++)
   {
      if (aMode== eModeFiltrage::eExp)
      {
          aDBuf[anX0] = 0;
          // left to right ,at end  aDBuf  contains "I  @ (Fx^|x| * x<0)"
           for (int anX = anX0+1; anX<anX1 ; anX++)
           {
               aDBuf[anX] =  aFact *(aDBuf[anX-1] + aLineIm[anX-1]);
           }
           // right to left, full convolution
           for (int anX = anX1-2; anX>=anX0 ; anX--)
           {
               aLineIm[anX]  +=(TIm)(aFact*aLineIm[anX+1] );  // now Line contains "I @  (Fx^|x| * x>=0)
               aLineIm[anX+1]+=(TIm)(aDBuf[anX+1] ); // now contains   I  @ Fx^|x|
           }
      }
      else
      {
           int aNbV = round_ni(aFact);
           // Not sure I want to handle these complicated case
           MMVII_INTERNAL_ASSERT_strong(anX0+aNbV<anX1-aNbV,"In Sq Avg, NbV too high");
          // specialized case for V=1 because (A) faster ? (B) that's what I need now and I am a lazy guy ...
           if ((aNbV==1) && (aMode==eModeFiltrage::eSqAvg))
          {
             // save value at end / begin of line
              TIm aVRes0 =    (aLineIm[anX0] +  aLineIm[anX0+1])/2.0;
              TIm aVRes1 =    (aLineIm[anX1-2] +  aLineIm[anX1-1])/2.0;

              TIm aV0 = aLineIm[anX0]; // Prec value
              TIm aV1 = aLineIm[anX0+1]; // current value

              for (int anX = anX0+1; anX<anX1-1 ; anX++)
              {
                  TIm aV2 = aLineIm[anX+1]; // next value
                  aLineIm[anX] = (aV0+aV1+aV2) / 3.0;
                  aV0 = aV1;
                  aV1 = aV2;
              }

              aLineIm[anX0] = aVRes0;
              aLineIm[anX1-1] = aVRes1;
          }
          else
          {
              tREAL8 aPrec = aLineIm[anX0];
              tREAL8 aS0   =  aPrec;
              aDBuf[anX0] = aS0;
              int aXEnd = anX0+2 * aNbV;
              for (int anX= anX0+1; anX<=aXEnd ; anX++)
              {
                  aS0 += aLineIm[anX];
                  aDBuf[anX] = aS0 / (anX0+1-anX);
                  //aDBuf[anX]= aS0 /();
              }

/*
              tREAL8  aSPrec;
              int aXPrec = anX0;
              for (int aDx=0; aDx<=aNbV ; aDx++)
              {
                  aS0 +=  aLineIm[anX0+aDx];
                  aNbP++;
              }
*/
              MMVII_INTERNAL_ERROR("Filter avegrag to implement");
          }
      }
   }
   // Normalization is outside the loop because the normalisation was being made with iterations
   if (aDataNorm)
   {
      for (int anX= anX0 ; anX<anX1 ; anX++)
         aLineIm[anX] /= aDataNorm[anX];
   }
}

template <class Type> Type * ImNormal(int aNbIter,cDataIm1D<Type> & aRes,Type aFact,int aX0,int aX1)
{
   aRes.Resize(cPt1di(aX0),cPt1di(aX1));
   aRes.InitCste(1.0);

   cIm1D<Type>  aBuf(aX0,aX1);
   OneLineFilterExp(aNbIter,aBuf.DIm().ExtractRawData1D(),aRes.ExtractRawData1D(),aFact,aX0,aX1,(float *)nullptr,eModeFiltrage::eExp);
 
   return aRes.ExtractRawData1D();
}

template <class Type> void  cLinearFilter<Type>::FilterExp
                            (
                                 bool Normalise,
                                 cDataIm2D<Type> & aIm,
                                 int   aNbIter,
                                 const cRect2 & aRect,
                                 const tFl &aFx,
                                 const  tFl &aFy,
                                 eModeFiltrage  aMode
                            )
{
// StdOut() << "OneLineFilterExpOneLineFilterExp=======================================================\n";
   MMVII_INTERNAL_ASSERT_strong(aRect.IncludedIn(aIm),"cLinearFilter Rect is outside");

   // Local copy to have quick access
   Type  **  aDIm = aIm.ExtractRawData2D();
   int anX0 = aRect.P0().x();
   int anY0 = aRect.P0().y();
   int anX1 = aRect.P1().x();
   int anY1 = aRect.P1().y();

   // Create a buf  to avoid sides effect
   // int aNbBuf = Norm1(aRect.Sz());
   cIm1D<tBase> aImBuf(Norm1(aRect.Sz()));
   cIm1D<tVal> aBufDupCol(aRect.Sz().y());
   
   cIm1D<tFl>  aImNormal(Norm1(aRect.Sz()));
   // tFl * aBufNorm = nullptr;

       //  Filter the lines , I @  Fx^|x|
   if (aFx != 0)
   {
      tBase * aDBuf = aImBuf.DIm().RawDataLin()-anX0;
      tFl * aDataNorm = (aMode== eModeFiltrage::eExp && Normalise) ? ImNormal(aNbIter,aImNormal.DIm(),aFx,anX0,anX1) : nullptr;
      
      for (int anY=anY0 ; anY<anY1 ; anY++)
      {
           OneLineFilterExp(aNbIter,aDBuf,aDIm[anY],aFx,anX0,anX1,aDataNorm,aMode);
      }
   }
       //  Filter the Column , I @  Fy^|y|
   if (aFy != 0)
   {
       tBase * aDBuf = aImBuf.DIm().RawDataLin()-anY0;
       tVal  * aDupCol = aBufDupCol.DIm().RawDataLin()-anY0;
       tFl * aDataNorm = (aMode==eModeFiltrage::eExp && Normalise) ? ImNormal(aNbIter,aImNormal.DIm(),aFy,anY0,anY1) : nullptr;
       for (int anX=anX0 ; anX<anX1 ; anX++)
       {
          // Transferate Column X in line buf aDupCol
          for (int anY=anY0 ; anY<anY1 ; anY++)
          {
             aDupCol[anY] = aDIm[anY][anX];
          }
          // Filter dup col
          OneLineFilterExp(aNbIter,aDBuf,aDupCol,aFy,anY0,anY1,aDataNorm,aMode);
          // Inverse transfer
          for (int anY=anY0 ; anY<anY1 ; anY++)
          {
             aDIm[anY][anX] = aDupCol[anY] ;
          }
       }
   }
}

template <class Type>
void  SquareAvgFilter(cDataIm2D<Type> & aDIm,int  aNbIt,int aSzX,int aSzY)
{
   if (aSzY<0)
      aSzY= aSzX;

   cLinearFilter<Type>::FilterExp(false,aDIm,aNbIt,aDIm,aSzX,aSzY,eModeFiltrage::eSqAvg);
}

template <class Type>
void  ExponentialFilter(bool Normalise,cDataIm2D<Type> & aDIm,int  aNbIt,const cRect2 & aR2,double Fx,double Fy)
{
   cLinearFilter<Type>::FilterExp(Normalise,aDIm,aNbIt,aR2,Fx,Fy);
}

template <class Type>
void  ExponentialFilter(cDataIm2D<Type> & aIm,int   aNbIter,double aFact)
{
    ExponentialFilter(true,aIm,aNbIter,aIm,aFact,aFact);
}

template <class Type>
void  ExpFilterOfStdDev(cDataIm2D<Type> & aIm,int   aNbIter,double aStdDev)
{
     ExponentialFilter(aIm,aNbIter,FactExpFromSigma2(Square(aStdDev)/aNbIter));
}
template <class Type>
void  ExpFilterOfStdDev(cDataIm2D<Type> & aIm,int   aNbIter,double aStdDevX,double aStdDevY)
{
     ExponentialFilter
     (
         true,
         aIm,
         aNbIter,
         aIm,
         FactExpFromSigma2(Square(aStdDevX)/aNbIter),
         FactExpFromSigma2(Square(aStdDevY)/aNbIter)
      );
}

template <class Type>
void  ExpFilterOfStdDev(cDataIm2D<Type> & aImOut,const cDataIm2D<Type> & aImIn,int   aNbIter,double aStdDev)
{
     aImIn.DupIn(aImOut);
     ExponentialFilter(aImOut,aNbIter,FactExpFromSigma2(Square(aStdDev)/aNbIter));
}


template <class Type>
void  ExponentialFilter(cDataIm1D<Type> & aDI1,int  aNbIt,double aFact)
{
   cIm2D<Type> aI2(aDI1);
   cRect2 aR2(aI2.DIm());
   cLinearFilter<Type>::FilterExp(true,aI2.DIm(),aNbIt,aR2,aFact,0.0);
}

template <class Type>
void  ExpFilterOfStdDev(cDataIm1D<Type> & aDI1,int  aNbIt,double aStdDev)
{
    ExponentialFilter(aDI1,aNbIt,FactExpFromSigma2(Square(aStdDev)/aNbIt));
}

template <class Type> cIm1D<Type>  ComputeExpFilterOfStdDev(const cDataIm1D<Type> & aDI1,int  aNbIt,double aStdDev)
{
    cIm1D<Type> aRes = aDI1.Dup();
    ExpFilterOfStdDev(aRes.DIm(),aNbIt,aStdDev);
    return aRes;
}

template <class Type> std::pair<cIm1D<Type>,cIm1D<Type>> ComputeAvgAndDev(const cDataIm1D<Type> & aDI1,int  aNbIt,double aStdDev)
{
    cIm1D<Type> aIm2 = aDI1.Dup();
    for (const auto & aP : aDI1)
        aIm2.DIm().SetV(aP,Square( aDI1.GetV(aP)));

   aIm2 = ComputeExpFilterOfStdDev(aIm2.DIm(),aNbIt,aStdDev);
   cIm1D<Type> aIm1 = ComputeExpFilterOfStdDev(aDI1,aNbIt,aStdDev);

   for (const auto & aP : aDI1)
   {
       Type & aV2 = aIm2.DIm().GetRDL(aP.x());
       aV2 = std::sqrt(std::max(Type(0.0),aV2-Square(aIm1.DIm().GetV(aP))));
   }

   return std::pair<cIm1D<Type>,cIm1D<Type>>(aIm1,aIm2);
}


/* ========================== */
/*       cImGrad              */
/* ========================== */


template <class Type> cImGrad<Type>::cImGrad(const cIm2D<Type> & aGx,const cIm2D<Type> &  aGy) :
    mGx   (aGx),
    mDGx  (&mGx.DIm()),
    mGy   (aGy),
    mDGy  (&mGy.DIm())
{
}
template <class Type> cImGrad<Type>::   cImGrad(const cPt2di & aSz) :
     cImGrad<Type>(cIm2D<Type>(aSz),cIm2D<Type>(aSz))
{
}

template <class Type> cImGrad<Type>::cImGrad(const cIm2D<Type> & aImIn) :
   cImGrad<Type>(aImIn.DIm().Sz())
{
}


/* ========================== */
/*       cTensor              */
/* ========================== */

template <class Type> cPtxd<Type,2> cTensor<Type>::Grad2Tens(const tPt& aGrad)
{
    cPt2dr aRhoTeta = ToPolar(ToR(aGrad),0.0);

    tREAL8 aRho = aRhoTeta.x();
    tREAL8 aTeta = aRhoTeta.y();
    return   cPtxd<Type,2>::FromPtR(FromPolar(aRho,2.0*aTeta));
}

template <class Type> cPtxd<Type,2> cTensor<Type>::Tens2Grad(const tPt& aGrad,Type aRho0)
{
    cPt2dr aRhoTeta = ToPolar(ToR(aGrad),0.0);

    tREAL8 aRho = (aRho0<0) ? aRhoTeta.x() : aRho0 ;
    tREAL8 aTeta = aRhoTeta.y();
    return  cPtxd<Type,2>::FromPtR(FromPolar(aRho,aTeta/2.0));
}

template <class Type> cImGrad<Type> cTensor<Type>::Grad2Tens(const cImGrad<Type>& aImGrad)
{
    cImGrad<Type> aImTens(aImGrad.mDGx->Sz());

    for (const auto & aPix :*aImGrad.mDGx)
    {
        tPt aGrad = aImGrad.Grad(aPix);
        tPt aTens = Grad2Tens(aGrad);
        aImTens.SetGrad(aPix,aTens);
    }

    return aImTens;
}

template <class Type>  tREAL8   cTensor<Type>::SigmaTensor(const std::vector<cPtxd<Type,2>>& aVTens)
{
    cWeightAv<tREAL8,tREAL8> aRx;
    cWeightAv<tREAL8,tREAL8> aRx2;
    cWeightAv<tREAL8,tREAL8> aRy;
    cWeightAv<tREAL8,tREAL8> aRy2;

    for (auto  aTens : aVTens)
    {
         tREAL8 aN = Norm2(aTens);
         if (aN)
         {
             aTens = aTens / Type(aN);
             aRx.Add(aN,aTens.x());
             aRx2.Add(aN,Square(aTens.x()));
             aRy.Add(aN,aTens.y());
             aRy2.Add(aN,Square(aTens.y()));
         }
    }
    if (aRx.SW()==0)
        return 0.0;

    tREAL8 aSigX2 = aRx2.Average() - Square(aRx.Average());
    tREAL8 aSigY2 = aRy2.Average() - Square(aRy.Average());

    return std::sqrt(std::max(0.0,aSigX2+aSigY2));

}


/* ========================== */
/*     cDataGenUnTypedIm      */
/* ========================== */

template  class cTensor<tREAL8>;
template  class cTensor<tREAL4>;



#define MACRO_INSTANTIATE_ExpoFilter(Type)\
template  class cImGrad<Type>;\
template  class cLinearFilter<Type>;\
template void ExponentialFilter(bool,cDataIm2D<Type> &,int,const cRect2 &,double,double);\
template void  ExponentialFilter(cDataIm2D<Type> & aIm,int   aNbIter,double aFact);\
template void  ExpFilterOfStdDev(cDataIm2D<Type> & aIm,int   aNbIter,double aStdDev);\
template void  ExpFilterOfStdDev(cDataIm2D<Type> & aIm,const cDataIm2D<Type> & aImIn,int   aNbIter,double aStdDev);\
template void  ExponentialFilter(cDataIm1D<Type> & aDI1,int  aNbIt,double aFact);\
template void  ExpFilterOfStdDev(cDataIm1D<Type> & aDI1,int  aNbIt,double aStdDev);\
template void  ExpFilterOfStdDev(cDataIm2D<Type> & aIm,int   aNbIter,double aFactX,double aFactY);\
template void  SquareAvgFilter(cDataIm2D<Type> & aDIm,int  aNbIt,int aSzX,int aSzY);\

MACRO_INSTANTIATE_ExpoFilter(tREAL4);
MACRO_INSTANTIATE_ExpoFilter(tREAL8);
MACRO_INSTANTIATE_ExpoFilter(tREAL16);
MACRO_INSTANTIATE_ExpoFilter(tINT4);
MACRO_INSTANTIATE_ExpoFilter(tINT2);
MACRO_INSTANTIATE_ExpoFilter(tINT1);


#define MACRO_INSTANTIATE_RealFilter(Type)\
template  cIm1D<Type>  ComputeExpFilterOfStdDev(const cDataIm1D<Type> & aDI1,int  aNbIt,double aStdDev);\
template  std::pair<cIm1D<Type>,cIm1D<Type>> ComputeAvgAndDev(const cDataIm1D<Type> & aDI1,int  aNbIt,double aStdDev);

MACRO_INSTANTIATE_RealFilter(tREAL4)
MACRO_INSTANTIATE_RealFilter(tREAL8)


/*
template class cDataTypedIm<aType,1>;\
template class cDataTypedIm<aType,2>;\
template class cDataTypedIm<aType,3>;


MACRO_INSTANTIATE_cDataTypedIm(tINT1)
MACRO_INSTANTIATE_cDataTypedIm(tINT2)
MACRO_INSTANTIATE_cDataTypedIm(tINT4)

MACRO_INSTANTIATE_cDataTypedIm(tU_INT1)
MACRO_INSTANTIATE_cDataTypedIm(tU_INT2)
MACRO_INSTANTIATE_cDataTypedIm(tU_INT4)

MACRO_INSTANTIATE_cDataTypedIm(tREAL4)
MACRO_INSTANTIATE_cDataTypedIm(tREAL8)
MACRO_INSTANTIATE_cDataTypedIm(tREAL16)
*/



};
