#include "MMVII_Tpl_Images.h"
#include "MMVII_Geom2D.h"



namespace MMVII
{
template <class Type> class  cAutoCorrelDir
{
public :

    cAutoCorrelDir(cDataGenUnTypedIm<2> & anIm,const cPt2di & aP0,double aRho,int aSzW) :
        mDIm   (&anIm),
        mP0    (aP0),
        mRho   (aRho),
        mSzW   (aSzW)
    {
    }

    cAutoCorrelDir(const cDataGenUnTypedIm<2> & anIm,const cPt2di & aP0,double aRho,int aSzW) :
        mDIm   (&(const_cast<cDataGenUnTypedIm<2>&>(anIm))),
        mP0    (aP0),
        mRho   (aRho),
        mSzW   (aSzW)
    {
    }

    cAutoCorrelDir(cDataGenUnTypedIm<2> & anIm, const cPt2di & aP0, double aRho, std::vector<cPt2dr> aIndW):
        mDIm (&anIm),
        mP0 (aP0),
        mRho(aRho),
        mIndW (aIndW)
    {
    }

    cAutoCorrelDir(const cDataGenUnTypedIm<2> & anIm, const cPt2di & aP0, double aRho, std::vector<cPt2dr> aIndW):
        mDIm (&(const_cast<cDataGenUnTypedIm<2>&>(anIm))),
        mP0 (aP0),
        mRho(aRho),
        mIndW (aIndW)
    {
    }

protected :

    cPt2dr  DoItOneStep(double aRho0, double aTeta0,int aNb,double aStep, bool RegularPatch=true)
    {
        double aScMax = -1e10;
        double aTetaMax = 0;
        for (int aK=-aNb; aK<=aNb ; aK++)
        {
            double aTeta =  aTeta0 + aK * aStep;
            double aVal =  CorrelTeta(aRho0,aTeta,RegularPatch) ;
            if (aVal >aScMax)
            {
                aScMax = aVal;
                aTetaMax = aTeta;
            }
        }
        return cPt2dr(aTetaMax,aScMax);
    }


    double  RCorrelOneOffset(const cPt2di & aP0,const cPt2dr & anOffset,int aSzW)
    {
        cMatIner2Var<double> aMat;
        for (int aDx=-aSzW ; aDx<=aSzW ; aDx++)
        {
            for (int aDy=-aSzW ; aDy<=aSzW ; aDy++)
            {
                cPt2di aP1 = aP0 + cPt2di(aDx,aDy);
                aMat.Add(mDIm->VI_GetV(aP1),
                         mDIm->GetVBL(ToR(aP1)+anOffset));
            }
        }
        return aMat.Correl();
    }

    double  RCorrelOneOffset(const cPt2dr & aP0,const cPt2dr & anOffset,std::vector<cPt2dr> aIndW)
    {
        cMatIner2Var<double> aMat;
        for (const auto aP: aIndW)
        {
            cPt2dr aP1 = aP0 + aP;
            aMat.Add(mDIm->GetVBL(aP1),mDIm->GetVBL(aP1+anOffset));
        }
        return aMat.Correl();
    }

    double  ICorrelOneOffset(const cPt2di & aP0,const cPt2di & anOffset,int aSzW)
    {
        cMatIner2Var<double> aMat;
        for (int aDx=-aSzW ; aDx<=aSzW ; aDx++)
        {
            for (int aDy=-aSzW ; aDy<=aSzW ; aDy++)
            {
                cPt2di aP1 = aP0 + cPt2di(aDx,aDy);
                aMat.Add(mDIm->VI_GetV(aP1),mDIm->VI_GetV(aP1+anOffset));
            }
        }
        return aMat.Correl();
    }

    double   ICensusOneOffset(const cPt2di & aP0,const cPt2di & anOffset,int aSzW)
    {
        double aVC1 = mDIm->VI_GetV(aP0);
        double aVC2 = mDIm->VI_GetV(aP0+anOffset);

        double aSomDif = 0.0;
        double aNb     = 0.0;
        for (const auto & aDP : cRect2::BoxWindow(aSzW))
        {
            double aV1 = mDIm->VI_GetV(aP0+aDP);
            double aV2 = mDIm->VI_GetV(aP0+aDP+anOffset);
            double aR1 = NormalisedRatioPos(aV1,aVC1);
            double aR2 = NormalisedRatioPos(aV2,aVC2);

            aSomDif += std::abs(aR1-aR2);
            aNb++;
        }
        double aRes = std::min(1.0,aSomDif / aNb);
        aRes = pow(aRes,0.25);

        return aRes;
    }



    double  CorrelTeta(double aRho, double aTeta, bool isRegularPatch)
    {
        if (isRegularPatch)
            return RCorrelOneOffset(mP0,
                                FromPolar(aRho,aTeta),
                                mSzW);
        else
            return RCorrelOneOffset(ToR(mP0),
                                    FromPolar(aRho,aTeta),
                                    mIndW);
    }


    cDataGenUnTypedIm<2>  *mDIm;
    cPt2di   mP0;
    double  mRho;
    int     mSzW;
    std::vector<cPt2dr> mIndW;
};


template <class Type> class cCutAutoCorrelDir : public cAutoCorrelDir<Type>
{
public :
    int mNumOut;
    double  mCorOut;

    cCutAutoCorrelDir(cDataGenUnTypedIm<2> & anIm,const cPt2di & aP0,double aRho,int aBuf,int aSzW ) :
        cAutoCorrelDir<Type> (anIm,aP0,aRho,aSzW),
        mVPt (SortedVectOfRadiusBuffer(0.0,aRho,aBuf,false)),  // concentric rings at radii aBuf, 2*aBuf, ... < aRho
        mNbPts                 (mVPt.size())
        {
        }

        cCutAutoCorrelDir(const cDataGenUnTypedIm<2> & anIm,const cPt2di & aP0,double aRho,int aBuf, int aSzW ) :
            cAutoCorrelDir<Type> (anIm,aP0,aRho,aSzW),
            mVPt (SortedVectOfRadiusBuffer(0.0,aRho,aBuf,false)),
            mNbPts                 (mVPt.size())
        {
        }

        cCutAutoCorrelDir(cDataGenUnTypedIm<2> & anIm,const cPt2di & aP0,double aRho,int aBuf,std::vector<cPt2dr> aIndW  ) :
            cAutoCorrelDir<Type> (anIm,aP0,aRho,aIndW),
            mVPt (SortedVectOfRadiusBuffer(0.0,aRho,aBuf,false)),
            mNbPts                 (mVPt.size())
        {
        }

        cCutAutoCorrelDir(const cDataGenUnTypedIm<2> & anIm,const cPt2di & aP0,double aRho,int aBuf, std::vector<cPt2dr> aIndW ) :
            cAutoCorrelDir<Type> (anIm,aP0,aRho,aIndW),
            mVPt (SortedVectOfRadiusBuffer(0.0,aRho,aBuf,false)),
            mNbPts                 (mVPt.size())
        {
        }

        void GetVPts()
        {
            for (const auto aPt: mVPt)
            {
                StdOut()<<"aPt X: "<<aPt.x()<<" Y: "<<aPt.y()<<std::endl;
            }
        }

        void writeImage(int aRho, std::string filename)
        {
            cDataIm2D<tU_INT1> aDIm (cPt2di(0,0),cPt2di(2*aRho,2*aRho));
            cPt2di aP2;
            for (const auto aPt: mVPt)
            {
                aP2 =cPt2di(aPt.x()+aRho,
                             aPt.y()+aRho);

                if (aDIm.Inside(aP2))
                    aDIm.SetV(aP2,1);
            }

        // save image
            aDIm.ToFile(filename);
        }


        void writeCorrelImage (int aRho, std::string filename)
        {
            cDataIm2D<tREAL4> aDIm (cPt2di(0,0),cPt2di(2*aRho,2*aRho),nullptr,eModeInitImage::eMIA_Null);
            cPt2di aP2;
            for (int aK=0 ; aK<mNbPts ; aK++)
            {
                double aCor = this->ICorrelOneOffset(this->mP0,mVPt[aK],this->mSzW);
                aP2 =   cPt2di(mVPt[aK].x()+aRho,
                            mVPt[aK].y()+aRho)  ;
                if (aDIm.Inside(aP2))
                    aDIm.SetV(aP2,aCor);
            }
            aDIm.ToFile(filename);
        }

    bool AutoCensusQ (const cPt2di & aP0,
                         double aRejetThreshold,
                         double aRejetCens)
    {

        this-> mP0 = aP0;

        double aCensusMax = 0 ;
        //int aKMax =-1 ;

        for (int aK=0; aK<mNbPts; aK++)
        {
            double aCensVal = 1.0 - this->ICensusOneOffset(this->mP0,mVPt[aK],this->mSzW);

            if (aCensVal>aRejetThreshold)
            {
                mCorOut = aCensVal;
                mNumOut = 0;
                return true;
            }

            if (aCensVal>aCensusMax)
            {
                aCensusMax = aCensVal;
                //aKMax= aK;
            }
        }

        //
        if (aCensusMax<aRejetCens)
        {
            mCorOut= aCensusMax;
            mNumOut= 1;
            return false;
        }
        return true;
    }


    bool  AutoCorrel(const cPt2di & aP0,
                        double aRejetInt,
                        double aRejetReel,
                        double aSeuilAccept,
                        cPt2dr * aPtrRes=0)
    {

        this->mP0 = aP0;
        double aCorrMax = -2;
        int    aKMax = -1;
        for (int aK=0 ; aK<mNbPts ; aK++)
        {
            double aCor = this->ICorrelOneOffset(this->mP0,mVPt[aK],this->mSzW);
            if (aCor > aSeuilAccept)
            {
                mCorOut = aCor;
                mNumOut = 0;
                return true;
            }
            if (aCor > aCorrMax)
            {
                aCorrMax = aCor;
                aKMax = aK;
            }
        }
        MMVII_INTERNAL_ASSERT_strong(aKMax!=-1,"AutoCorrel no K" );
        if (aCorrMax < aRejetInt)
        {
            mCorOut = aCorrMax;
            mNumOut = 1;
            return false;
        }

        cPt2dr aRhoTeta = ToPolar<tREAL8>(ToR(mVPt[aKMax]),0.0);

        double aStep0 = 1/(aRhoTeta.x()+1e-8);
        cPt2dr aRes1 =  this->DoItOneStep(aRhoTeta.x(),aRhoTeta.y(),2,aStep0*0.5);

        if (aRes1.y()>aSeuilAccept)
        {
            mNumOut = 2;
            mCorOut = aRes1.y();
            return true;
        }
        if (aRes1.y()<aRejetReel)
        {
            mNumOut = 3;
            mCorOut = aRes1.y();
            return false;
        }

        cPt2dr aRes2 =  this->DoItOneStep(aRhoTeta.x(), aRes1.x(),2,aStep0*0.2);

        if (aPtrRes)
            *aPtrRes = aRes2;

        mNumOut = 4;
        mCorOut = aRes2.y();
        return aRes2.y() > aSeuilAccept;

        return true;
    }



    bool  AutoCorrelNonRegularPatch(const cPt2di & aP0,
                                   double aRejetInt, // 0.4
                                   double aRejetReel, //0.5
                                   double aSeuilAccept // 0.6
                                   )
    {

        this->mP0 = aP0;
        double aCorrMax = -2;
        int    aKMax = -1;
        for (int aK=0 ; aK<mNbPts ; aK++)
        {
            double aCor = this->RCorrelOneOffset(ToR(this->mP0),ToR(mVPt[aK]),this->mIndW);
            if (aCor > aSeuilAccept)
            {
                mCorOut = aCor;
                mNumOut = 0;
                return true;
            }
            if (aCor > aCorrMax)
            {
                aCorrMax = aCor;
                aKMax = aK;
            }
        }
        MMVII_INTERNAL_ASSERT_strong(aKMax!=-1,"AutoCorrel no K" );
        if (aCorrMax < aRejetInt)
        {
            mCorOut = aCorrMax;
            mNumOut = 1;
            return false;
        }

        cPt2dr aRhoTeta = ToPolar<tREAL8>(ToR(mVPt[aKMax]),0.0);

        double aStep0 = 1/(aRhoTeta.x()+1e-8);
        cPt2dr aRes1 =  this->DoItOneStep(aRhoTeta.x(),aRhoTeta.y(),2,aStep0*0.5,false);

        if (aRes1.y()>aSeuilAccept)
        {
            mNumOut = 2;
            mCorOut = aRes1.y();
            return true;
        }
        if (aRes1.y()<aRejetReel)
        {
            mNumOut = 3;
            mCorOut = aRes1.y();
            return false;
        }

        cPt2dr aRes2 =  this->DoItOneStep(aRhoTeta.x(),aRes1.x(),2,aStep0*0.2,false);

        mNumOut = 4;
        mCorOut = aRes2.y();
        return aRes2.y() > aSeuilAccept;
    }

private :
    std::vector<cPt2di> mVPt;
    int mNbPts;
};



/* ========================== */
/*     INSTANTIATION          */
/* ========================== */


#define INSTANTIATE_CUT_CORREL(TYPE)\
template class cCutAutoCorrelDir<TYPE>;

#define INSTANTIATE_CORREL(TYPE)\
template class cAutoCorrelDir<TYPE>;

INSTANTIATE_CORREL(tU_INT1);
INSTANTIATE_CORREL(tU_INT2);
INSTANTIATE_CORREL(tREAL4);

INSTANTIATE_CUT_CORREL(tU_INT1);
INSTANTIATE_CUT_CORREL(tU_INT2);
INSTANTIATE_CUT_CORREL(tREAL4);

}
