#include "MMVII_Image2D.h"
#include "MMVII_Matrix.h"
#include "MMVII_SysSurR.h"
#include "MMVII_Geom2D.h"



namespace MMVII
{

///  Class for computing Least Square  quadratic approximation of function in dim 2
/*
class cComputD2LsqQuadrApprox
{
    public :
       /// Center : to possibly have better numericall statbility
       cComputD2LsqQuadrApprox(const cPt2dr & aCenter= {0.0,0.0});

       void AddObs(const cPt2dr & aPt,tREAL8 aVal,tREAL8 aWeight=1.0);
       void ComputeSol();

       void Reset();

       const  cDenseMatrix<tREAL8> &  MatPt() const;
       const cPt2dr& ExtremLoc() const ;
       cPt2dr        ExtremGlob() const;

    private :
         cPt2dr                    mCenter;
         cLeasSqtAA<tREAL8>        mSysPol;
         cDenseVect<tREAL8>        mVectPol;
         cDenseMatrix<tREAL8>      mMatPt;
         cDenseVect<tREAL8>        mVectPt;

         cPt2dr                    mExtremLoc;
};
*/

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

        cAutoCorrelIm (tIm anIm,const cPt2di & aP0,int aNbSample,int aSzW) ;

        /// return self correlation for an given offset
        tREAL8  BasicAutoCorrelOfIntegerOffset(const cPt2di & anOffset);


        static constexpr tREAL8 TheDefVal = - 2.0;

        bool DeplIsOk(const cPt2di & aDep) const;
        bool PtIsOk(const cPt2di & aDep)   const;

        void  ComputeL2();

     private :

        tIm      mIm;
        tDIm&    mDIm;

        cBox2di  mIBoxOk;
        cPt2di   mP0;
        int      mNbSample;
        int      mSzW;
        cPt2di   mPtSzW;
        bool     mIsOk;
};


template <class TypeElem>
cAutoCorrelIm<TypeElem>::cAutoCorrelIm
(
        tIm            anIm,
        const cPt2di & aP0,
        int            aNbSample,
        int            aSzW
 ) :
   mIm        (anIm),
   mDIm       (mIm.DIm()),
   mIBoxOk    (mDIm.Dilate(-aSzW)),
   mP0        (aP0),
   mNbSample  (aNbSample),
   mSzW       (aSzW),
   mPtSzW     (cPt2di::PCste(mSzW)),
   mIsOk      (DeplIsOk(mPtSzW)&&DeplIsOk(-mPtSzW))
{
}


template <class TypeElem> bool
     cAutoCorrelIm<TypeElem>::PtIsOk(const cPt2di & aDep) const
{
    return mIBoxOk.IncludedIn(aDep);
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
     cRect2  aRect =  cRect2::BoxWindow(mP0,mSzW);

     for (const auto & aPt : aRect)
     {
         aMat.Add(1.0,mDIm.GetV(aPt),mDIm.GetV(aPt+anOffset));
     }

     return aMat.Correl();
}
template class cAutoCorrelIm<tREAL4>;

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
 *   Check that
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


