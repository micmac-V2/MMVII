#include "MMVII_Image2D.h"
#include "MMVII_Matrix.h"
#include "MMVII_SysSurR.h"
#include "MMVII_Geom2D.h"



namespace MMVII
{



cComputD2LsqQuadrApprox::cComputD2LsqQuadrApprox(const cPt2dr & aCenter):
    mCenter  (aCenter),
    mSysPol  (6),
    mVectPol (6),
    mMatPt   (2),
    mVectPt  (2)
{
}
const cPt2dr &cComputD2LsqQuadrApprox::ExtremLoc() const {return mExtremLoc;}
cPt2dr cComputD2LsqQuadrApprox::ExtremGlob() const {return mExtremLoc+mCenter;}

const  cDenseMatrix<tREAL8> &  cComputD2LsqQuadrApprox::MatPt() const
{
    return mMatPt;
}


void cComputD2LsqQuadrApprox::Reset(const cPt2dr & aCenter)
{
    mCenter =aCenter;
    Reset();
}

void cComputD2LsqQuadrApprox::Reset()
{
    mSysPol.PublicReset();
}



void cComputD2LsqQuadrApprox::AddObs(const cPt2dr & aPtInit,tREAL8 aVal,tREAL8 aWeight)
{
    cPt2dr aPt = aPtInit - mCenter;
    // A0 + A1 X + A2 Y + A3 X^2 + 2 A4 XY + A5 Y ^2
    mVectPol(0) = 1.0;
    mVectPol(1) = aPt.x();
    mVectPol(2) = aPt.y();
    mVectPol(3) = Square(aPt.x());
    mVectPol(4) = 2* aPt.x() * aPt.y();
    mVectPol(5) = Square(aPt.y());
    mSysPol.PublicAddObservation(aWeight,mVectPol,aVal);
}

void cComputD2LsqQuadrApprox::ComputeSol()
{
    cDenseVect<tREAL8>  aSolPol = mSysPol.PublicSolve();

    // #### 2 #####   From the polynom get the extremum
    //   P.x  =  (A3 A4)-1  (-A1/2)
    //   P.y     (A4 A5)    (-A2/2)
    mMatPt.SetElem(0,0,aSolPol(3));
    mMatPt.SetElem(1,0,aSolPol(4));
    mMatPt.SetElem(0,1,aSolPol(4));
    mMatPt.SetElem(1,1,aSolPol(5));

    mVectPt(0) = -aSolPol(1)/2.0;
    mVectPt(1) = -aSolPol(2)/2.0;

    cDenseVect<tREAL8> aSolPt = mMatPt.SolveColumn(mVectPt);

    mExtremLoc = cPt2dr(aSolPt(0),aSolPt(1));
}




/** Class offering facilities for computing  auto-correlation in a point of 1 image */

template <class TypeElem> class  cAutoCorrelIm
{
    public :

        typedef cIm2D<TypeElem>      tIm;
        typedef cDataIm2D<TypeElem>  tDIm;

        cAutoCorrelIm (const tIm anIm,const cPt2di & aP0,int aSzW,int aNbSample) ;

        bool IsOk() const;

        const cResulSymEigenValue<tREAL8> & RSEV() const;


   private :



        static constexpr tREAL8 TheDefVal = - 2.0;

        bool DeplIsOk(const cPt2di & aDep) const;
        bool PtIsOk(const cPt2di & aDep)   const;
        void AssertIsOk() const;

       // void  ComputeL2();


        /// return self correlation for an given offset
        tREAL8  BasicAutoCorrelOfIntegerOffset(const cPt2di & anOffset);


        const tIm      mIm;
        const tDIm&    mDIm;

        cBox2di  mIBoxOk;
        cPt2di   mP0;
        int      mNbSample;
        int      mSzW;
        cPt2di   mPtSample;
        bool     mIsOk;
        cComputD2LsqQuadrApprox mLsqFit;
        cResulSymEigenValue<tREAL8>  mRSEV;
};


template <class TypeElem>
cAutoCorrelIm<TypeElem>::cAutoCorrelIm
(
        tIm            anIm,
        const cPt2di & aP0,
        int            aSzW,
        int            aNbSample
 ) :
   mIm        (anIm),
   mDIm       (mIm.DIm()),
   mIBoxOk    (mDIm.Dilate(-aSzW)),
   mP0        (aP0),
   mNbSample  (aNbSample),
   mSzW       (aSzW),
   mPtSample  (cPt2di::PCste(mNbSample)),
   mIsOk      (DeplIsOk(mPtSample)&&DeplIsOk(-mPtSample)),
   mLsqFit    (ToR(mP0)),
   mRSEV      (2)
{
    /*
    {
        StdOut() << " P0=" << mP0 << " PtS=" << mPtSample << " IsOk=" << mIsOk << "\n";
        StdOut() << " BOX=" << mIBoxOk.P0() << " " << mIBoxOk.P1() << "\n";
    }*/

    if (!mIsOk)
        return;


    cRect2 aRSample = cRect2::BoxWindow(mNbSample);

    for (const auto & aPix: aRSample)
    {
        tREAL8 aCorrel = BasicAutoCorrelOfIntegerOffset(aPix);
        mLsqFit.AddObs(ToR(mP0+aPix),aCorrel);
    }
    mLsqFit.ComputeSol();

    mRSEV = mLsqFit.MatPt().SymEigenValue() ;
}


template <class TypeElem> bool
     cAutoCorrelIm<TypeElem>::IsOk() const
{
    return mIsOk;
}

template <class TypeElem> void
     cAutoCorrelIm<TypeElem>::AssertIsOk() const
{
   MMVII_INTERNAL_ASSERT_always(IsOk(),"cAutoCorrelIm<TypeElem>::AssertIsOk");
}

template <class TypeElem>
    const cResulSymEigenValue<tREAL8> & cAutoCorrelIm<TypeElem>::RSEV() const
{
   AssertIsOk();
   return mRSEV;
}


template <class TypeElem> bool
     cAutoCorrelIm<TypeElem>::PtIsOk(const cPt2di & aPt) const
{
    return mIBoxOk.Inside(aPt);
}

template <class TypeElem> bool
     cAutoCorrelIm<TypeElem>::DeplIsOk(const cPt2di & aDep) const
{
    return PtIsOk(mP0+aDep);
}


template <class TypeElem>
  tREAL8 cAutoCorrelIm<TypeElem>::BasicAutoCorrelOfIntegerOffset(const cPt2di & anOffset)
{
     cMatIner2Var<tREAL8> aMat;
     cRect2  aRect =  cRect2::BoxWindow(mSzW);

     // static int aCpt=0 ; aCpt++;
    // StdOut() << "BasicAutoCorrelOfIntegerOffset " << aCpt << "\n";
     cPt2di aP1 = mP0+anOffset;
     for (const auto & aDP : aRect)
     {
         aMat.Add(1.0,mDIm.GetV(mP0+aDP),mDIm.GetV(aP1+aDP));
     }

     return aMat.Correl();
}
template class cAutoCorrelIm<tREAL4>;


cIm2D<tREAL4> ImTestAutoCorrel(const cIm2D<tREAL4> anImIn,int aSzW,int aSzFit)
{
    const cDataIm2D<tREAL4>& aDImIn = anImIn.DIm();
    cPt2di aSzIm = aDImIn.Sz();
    cIm2D<tREAL4> aImOut (aSzIm,nullptr,eModeInitImage::eMIA_Null);

    cRect2 aRect = aDImIn.Dilate(-(aSzW+aSzFit));

    for (const auto & aPix :aRect)
    {
        // StdOut() << "PIXxx=" << aPix << "\n";
        cAutoCorrelIm anACI(anImIn,aPix,aSzW,aSzFit);
        const cResulSymEigenValue<tREAL8> &  aRSEV = anACI.RSEV();

      //  StdOut() << " EVVVV=" << aRSEV.EigenValues() << "\n";

        tREAL8 anEV = -aRSEV.EigenValues()(1);

        aImOut.DIm().SetV(aPix,1/std::max(anEV,1e-3));
    }

    return aImOut;
}


  /**********************************************************/
  /*                                                        */
  /*              TEST                                      */
  /*                                                        */
  /**********************************************************/

  /// class for generating values of a random quatric 2D function
class  cRanQuadD2
{
    public :
        cRanQuadD2(const cPt2dr& aC0);
        tREAL8 ValueOfPt(const cPt2dr & aPt) const;
        const cPt2dr& Center() const {return mCenter;}

   // private:
        cPt2dr mU;     //1 st eigen vect
        cPt2dr mV;     // 2 nd eigent vec
        tREAL8 mVpU;   // 1 st eigen value
        tREAL8 mVpV;   // 2 nd eigven value
        tREAL8 mV0;    // val of fon a extremum

     //   cPt2dr  mC0;        // Approx center , to staibilize equation
        cPt2dr  mDeltaC;    // Diff to approx center
        cPt2dr  mCenter;    // Real center
};


cRanQuadD2::cRanQuadD2(const cPt2dr& aC0) :
    mU       (FromPolar(1.0,RandUnif_Angle())), // Random Dir
    mV       (mU * cPt2dr(0,1)),                 // Orthog
    mVpU     (RandUnif_C_NotNull(1e-3)),          // Any value !=0 for inversibility
    mVpV     (RandUnif_C_NotNull(1e-3)),          // Any value !=0 for inversibility
    mV0      (RandUnif_C() * 10.0),               // Any value at extremum
  //  mC0      (aC0),                               // memo offset
    mDeltaC  (cPt2dr::PRand()),                   // small randomdiff
    mCenter  (aC0+mDeltaC)                        // center =offset + diff
{
}

tREAL8  cRanQuadD2::ValueOfPt(const cPt2dr & aPt) const
{
    cPt2dr aPLoc = (aPt-mCenter) / mU;

    return mV0 + mVpU * Square(aPLoc.x()) +  mVpV * Square(aPLoc.y());
}

/**  Test  "cComputD2LsqQuadrApprox"  with "cRanQuadD2" .
 *   Check that extremum computed = theoreticall one
*/
void OneBench_cComputD2LsqQuadrApprox()
{
    cPt2dr aC0  = cPt2dr::PRand() * 1000.0;

    cRanQuadD2 aRQ2(aC0);
    cComputD2LsqQuadrApprox aQuaqApp(aC0+cPt2dr::PRandC());
    cRect2 aRect = cRect2::BoxWindow(ToI(aC0),RandInInterval(1,4));

    for (const auto &aPix :aRect)
    {
        cPt2dr aPt =  ToR(aPix);
        tREAL8 aVal = aRQ2.ValueOfPt(aPt);
        aQuaqApp.AddObs(aPt,aVal,RandInInterval(0.5,1.5));
    }
    aQuaqApp.ComputeSol();
    tREAL8 aDif = Norm2(aQuaqApp.ExtremGlob() - aRQ2.Center()) ;
    MMVII_INTERNAL_ASSERT_bench(aDif<1e-8," Center OneBench_cComputD2LsqQuadrApprox");
  //  StdOut()  <<    Norm2(aQuaqApp.ExtremGlob() - aRQ2.Center()) << "\n";
}


/** Check cAffineExtremum :
 *    * put a pure quadratic form in image with cRanQuadD2
 *    * compute refined extrem, starting from a point a few pixel dist
 *    * check computed = theoreticall
*/
void OneBench_RefineExtrem()
{
    cPt2di aSzIm(RandInInterval(50,100),RandInInterval(50,100));
    cPt2dr aMil =  ToR(aSzIm) / 2.0;

    cRanQuadD2 aRQD(aMil);
    // make it a very smoothfunction
    aRQD.mVpU = RandInInterval(0.1,0.2);
    aRQD.mVpV = RandInInterval(0.1,0.2);

    cIm2D<tREAL8> anIm(aSzIm);
    cDataIm2D<tREAL8> & aDIm = anIm.DIm();
    for (const auto & aPix : aDIm)
    {
        aDIm.SetV(aPix,aRQD.ValueOfPt(ToR(aPix)));
    }

    cAffineExtremum<tREAL8> aRefExt(aDIm,5.0);
    cPt2dr aP0 = aMil + cPt2dr::PRandC()*2.0;
    cPt2dr anExCom = aRefExt.StdIter(aP0,1e-9,10);

    tREAL8 aDif = Norm2(anExCom - aRQD.mCenter ) ;
    MMVII_INTERNAL_ASSERT_bench(aDif<1e-4," Center OneBench_cComputD2LsqQuadrApprox");
   // StdOut() << anExCom - aRQD.mCenter << "\n";
}

void BenchAutoCorrel(cParamExeBench & aParam)
{
        if (! aParam.NewBench("AutoCorrel")) return;

        for (int aK=0 ; aK<100; aK++)
            OneBench_cComputD2LsqQuadrApprox();

        for (int aK=0 ; aK<20; aK++)
        {
            OneBench_RefineExtrem();
        }

        aParam.EndBench();
}



};   // namespace MMVII


