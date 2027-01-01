#include "MMVII_TLS.h"
#include "MMVII_Sensor.h"
#include "MMVII_Geom3D.h"

/**
   \file ImportTLS.cpp

   \brief import static scan into instrument geometry
*/


namespace MMVII
{
/* ********************************************************** */
/*                                                            */
/*                 cAppli_ImportTLS                    */
/*                                                            */
/* ********************************************************** */

class cAppli_ImportTLS : public cMMVII_Appli
{
public :
    cAppli_ImportTLS(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec);
    int Exe() override;
    void importOneScan(int aScanNum);
    cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override ;
    cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override ;

    std::vector<cOneHelpSampleCmp>  Samples() const override;

    void getAnglesMinMax();
    void estimatePhiStep();
    void computeLineCol();
    tREAL8 doVerticalize(); //< returns correction angle applied
    void testLineColError();
    void fixLineColRasterDirections(); //< flip ligne or col to be coherent with raster geometry
    void computeAngStartStep();
    void exportThetas(const std::string & aFileName, int aNbThetas, bool aCompareToCol);
private :
    cPhotogrammetricProject  mPhProj;

    // Mandatory Arg
    std::string              mNameFile;
    std::string              mStationName;

    // Optional Arg
    std::vector<std::string> mScanNames; // vector, scan name for each scan in file
    std::string              mStrInput2TLS;
    bool                     mForceStructured;
    bool                     mDoVerticalize;
    bool                     mForceGreenAsIntensity;
    cPt2dr                   mIntensityMinMax;
    cPt2dr                   mDistanceMinMax;
    tREAL8                   mIncidenceMin;
    tREAL8                   mMaskBufferSteps;
    tREAL8                   mSigma;              ///< in m
    cPt2di                   mDecimXY;            ///< skip one point out of mDecimXY in x and y
    tREAL8                   mDistNoiseSigma;

    // data
    tREAL8 mPhiStepApprox;
    tREAL8 mThetaStepApprox;
    cTLSImporter mSL_importer;
};

cAppli_ImportTLS::cAppli_ImportTLS(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec) :
    cMMVII_Appli    (aVArgs,aSpec),
    mPhProj         (*this),
    mStrInput2TLS   ("ijk"),
    mForceStructured(false), // skip all checks, suppose all the points are present and ordered by col
    mDoVerticalize  (false),
    mForceGreenAsIntensity (false),
    mIntensityMinMax({0.01,0.98}),
    mDistanceMinMax ({0.,200.}),
    mIncidenceMin   (0.01),
    mMaskBufferSteps(1.),
    mSigma          (0.002),
    mDecimXY        (1,1),
    mDistNoiseSigma (0.),
    mPhiStepApprox  (NAN)
{
}

cCollecSpecArg2007 & cAppli_ImportTLS::ArgObl(cCollecSpecArg2007 & anArgObl)
{
    return anArgObl
           <<  Arg2007(mNameFile ,"Name of Input File",{eTA2007::FileCloud})
           <<  Arg2007(mStationName ,"Station name")
        ;
}

cCollecSpecArg2007 & cAppli_ImportTLS::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
    return    anArgOpt
           << AOpt2007(mScanNames,"ScanNames","Scan names (size = number of scans in file, default is 'a','b'...)")
           << AOpt2007(mStrInput2TLS,"Transfo","Transfo to have primariy rotation axis as Z and X as theta origin",{{eTA2007::HDV}})
           << AOpt2007(mForceStructured,"Structured","Suppose the scan is structured, skip all checks",{{eTA2007::HDV}})
           << AOpt2007(mDoVerticalize,"Vert","Try to verticalize scan columns",{{eTA2007::HDV}})
           << AOpt2007(mForceGreenAsIntensity,"GreenAsI","Use green value as intensity",{{eTA2007::HDV}})
           << AOpt2007(mIntensityMinMax,"FilterIntensity","Filter on min and max intensity",{{eTA2007::HDV}})
           << AOpt2007(mDistanceMinMax,"FilterDistance","Filter on min and max distance",{{eTA2007::HDV}})
           << AOpt2007(mIncidenceMin,"FilterIncidence","Filter on min incidence (rad)",{{eTA2007::HDV}})
           << AOpt2007(mMaskBufferSteps,"MaskBuffer","Final mask buffer in hz scan steps",{{eTA2007::HDV}})
           << AOpt2007(mSigma,"Sigma","Initial sigma of measurements (in m)",{{eTA2007::HDV}})
           << AOpt2007(mDecimXY,"DecimXY","Keep one point out of DecimXY, in line and col",{{eTA2007::HDV}})
           << AOpt2007(mDistNoiseSigma,"DistNoiseSigma","Sigma of added noise on distance",{{eTA2007::HDV}})
        ;
}


void cAppli_ImportTLS::estimatePhiStep()
{
    StdOut() << "estimatePhiStep\n";
    // find phi step
    // as median of phi differences for consecutive points, with no missing points between them (median disregards column changes)
    tREAL8 previousPhi = NAN;
    mPhiStepApprox = INFINITY; // signed value that is min in abs. For successive points on one column
    tREAL8 angularPrecisionInSteps = 0.01; // we suppose that theta changes slower than phi... prevents scanline change and pole error
    bool aPreviousWasMissing = true; // do not check for steps with 2 points if there are missing points between them

    const int aNbSamples = 1000;
    const int aNbFollowingSamples = 10;
    std::vector<tREAL8> allPhiDiff;
    allPhiDiff.reserve(aNbSamples);

    for (size_t i=0; i< mSL_importer.mVectPtsTPD.size(); ++i)
    {
        auto & aPtAng = mSL_importer.mVectPtsTPD[i];
        if (aPtAng.z()<mSL_importer.DistMinToExist())
        {
            aPreviousWasMissing = true;
            continue;
        }
        if (!aPreviousWasMissing)
        {
            allPhiDiff.push_back(aPtAng.y()-previousPhi);
            if (allPhiDiff.size()==aNbSamples)
                break;
            if (allPhiDiff.size()%aNbFollowingSamples==aNbFollowingSamples-1) // every now and then
            {
                // jump to an other part of the scan
                i += 0.6*mSL_importer.mVectPtsTPD.size()/aNbSamples/aNbFollowingSamples - allPhiDiff.size();
                aPreviousWasMissing = true; // after the jump we missed points
                continue;
            }
        }
        previousPhi = aPtAng.y();
        aPreviousWasMissing = false;
    }
    mPhiStepApprox = NonConstAvgWithoutExtr(allPhiDiff);
    StdOut() << "phiStep " << mPhiStepApprox << "   median=" << NonConstMediane(allPhiDiff) << "\n";

    // estimate mThetaStepApprox
    // search for nb points in one col
    tREAL8 aMinAngToZenith = 0.1;
    for (size_t i=0; i<mSL_importer.mVectPtsTPD.size()-1; ++i)
    {
        auto aPtAng1 = mSL_importer.mVectPtsTPD[i];
        if (aPtAng1.z()<mSL_importer.DistMinToExist()) continue;
        if (fabs(fabs(aPtAng1.y())-M_PI/2)<aMinAngToZenith) continue;
        for (size_t j=i+1; j<mSL_importer.mVectPtsTPD.size(); ++j)
        {
            auto aPtAng2 = mSL_importer.mVectPtsTPD[j];
            if (aPtAng2.z()<mSL_importer.DistMinToExist()) continue;
            if (fabs(fabs(aPtAng2.y())-M_PI/2)<aMinAngToZenith) continue;
            if ((aPtAng2.y()-aPtAng1.y())/mPhiStepApprox < angularPrecisionInSteps)
            {
                mThetaStepApprox = aPtAng2.x()-aPtAng1.x();
                if (mThetaStepApprox>M_PI)
                    mThetaStepApprox-=2*M_PI;
                if (mThetaStepApprox<-M_PI)
                    mThetaStepApprox+=2*M_PI;
                StdOut() << "ThetaStep " << mThetaStepApprox << "\n";
                return;
            }
        }
    }
}

void cAppli_ImportTLS::computeLineCol()
{
    StdOut() << "computeLineCol\n";
    computeAngStartStep();
    if (mSL_importer.HasRowCol())
    {
        mSL_importer.checkLineCol();
        return; // nothing to do
    }
    tREAL8 aColChangeDetectorInPhistep = 8;

    // compute line and col for each point
    mSL_importer.mVectPtsLine.resize(mSL_importer.mVectPtsXYZ.size());
    mSL_importer.mVectPtsCol.resize(mSL_importer.mVectPtsXYZ.size());
    mSL_importer.mNbCol = 0;
    tREAL8 previousPhi = NAN;
    //tREAL8 previousTheta = NAN;
    mSL_importer.mNbLine = 0;
    int aCurrLine = -1;
    int aCurrCol = 0;
    StdOut() << "work in computeLineCol\n";
    for (size_t i=0; i<mSL_importer.mVectPtsTPD.size(); ++i)
    {
        auto & aPtAng = mSL_importer.mVectPtsTPD[i];
        if (aPtAng.z()<mSL_importer.DistMinToExist())
        {
            //mSL_importer.mVectPtsLine[i] = 0;
            //mSL_importer.mVectPtsCol[i] = 0;
            aCurrLine++;
            mSL_importer.mVectPtsLine[i] = aCurrLine;
            mSL_importer.mVectPtsCol[i] = aCurrCol;
            if (aCurrLine>=mSL_importer.mNbLine)
                mSL_importer.mNbLine = aCurrLine+1;
            continue;
        }
        if (mSL_importer.NoMiss())
            aCurrLine++;
        else
            aCurrLine = (aPtAng.y()-mSL_importer.mPhiStart)/mPhiStepApprox+0.5;

        if (-(aPtAng.y()-previousPhi)/mPhiStepApprox > aColChangeDetectorInPhistep)
        {
            aCurrCol++;
            aCurrLine=0;
        }

        if (aCurrLine>=mSL_importer.mNbLine)
            mSL_importer.mNbLine = aCurrLine+1;

        mSL_importer.mVectPtsLine[i] = aCurrLine;
        mSL_importer.mVectPtsCol[i] = aCurrCol;
        //previousTheta = aPtAng.x();
        previousPhi = aPtAng.y();
    }
    mSL_importer.mNbCol = aCurrCol + 1;
    StdOut() << "Max col found: "<<mSL_importer.mNbCol<<"\n";
    StdOut() << "Max line found: "<<mSL_importer.mNbLine<<"\n";

    StdOut() << "Image size: "<<cPt2di(mSL_importer.mNbCol, mSL_importer.mNbLine)<<"\n";

    MMVII_INTERNAL_ASSERT_tiny((mSL_importer.mNbCol>1) && (mSL_importer.mNbLine>1),
                               "Image size found incorrect")

    mSL_importer.mHasRowCol = true;

    if (mSL_importer.IsStructured())
    {
        int aIndexMidFirstCol = mSL_importer.mNbLine/2;
        int aIndexMidSecondCol = mSL_importer.mNbLine*3./2;
        mSL_importer.mThetaStart = mSL_importer.mVectPtsTPD.at(aIndexMidFirstCol).x();
        mSL_importer.mThetaStep = mSL_importer.mVectPtsTPD.at(aIndexMidSecondCol).x() - mSL_importer.mVectPtsTPD.at(aIndexMidFirstCol).x();
    }

    int mThetaDir = -1; // TODO: compute!
    // precise estimation of mThetaStep and mPhiStep;
    aCurrCol = 0;
    tREAL8 aAvgTheta = 0.;
    long aNbTheta = 0;
    tREAL8 aLoopCorrection = 0.;
    std::vector<tREAL8> allThetaAvg(mSL_importer.mNbCol+1);
    int aLineLimitDown = mSL_importer.mNbLine * 0.2;
    int aLineLimitUp = mSL_importer.mNbLine * 0.8;
    for (size_t i=0; i<mSL_importer.mVectPtsTPD.size(); ++i)
    {
        auto & aPtAng = mSL_importer.mVectPtsTPD[i];
        if (aPtAng.z()<mSL_importer.DistMinToExist())
            continue;
        if ((mSL_importer.mVectPtsLine[i]>aLineLimitUp) || (mSL_importer.mVectPtsLine[i]<aLineLimitDown))
            continue; // avoid points where theta is not well defined
        if (aCurrCol!=mSL_importer.mVectPtsCol[i])
        {
            aAvgTheta = aAvgTheta/aNbTheta + aLoopCorrection;
            if ((aCurrCol>0) && (fabs(aAvgTheta-allThetaAvg[aCurrCol-1])>M_PI))
            {
                aAvgTheta -= aLoopCorrection;
                aLoopCorrection += 2*M_PI * mThetaDir;
                aAvgTheta += aLoopCorrection;
            }
            allThetaAvg[aCurrCol] = aAvgTheta;
            aCurrCol = mSL_importer.mVectPtsCol[i];
            aAvgTheta = 0;
            aNbTheta = 0;
        }
        aAvgTheta += aPtAng.x();
        ++aNbTheta;
    }
    aAvgTheta = aAvgTheta/aNbTheta + aLoopCorrection;
    if ((aCurrCol>0) && (fabs(aAvgTheta-allThetaAvg[aCurrCol-1])>M_PI))
    {
        aAvgTheta -= aLoopCorrection;
        aLoopCorrection += 2*M_PI * mThetaDir;
        aAvgTheta += aLoopCorrection;
    }
    allThetaAvg[aCurrCol] = aAvgTheta;

    std::vector<tREAL8> allThetaDiff(mSL_importer.mNbCol);
    for (unsigned int i=0;i<allThetaDiff.size();++i)
        allThetaDiff[i] = allThetaAvg[i+1]-allThetaAvg[i];
    tREAL8 aThetaStep = NonConstAvgWithoutExtr(allThetaDiff);
    StdOut() << "ThetaStep: " << aThetaStep << "\n";
    mSL_importer.checkLineCol();
}


void cAppli_ImportTLS::computeAngStartStep()
{
    StdOut() << "computeAngStartStep\n";
    std::cout<<mSL_importer.mVectPtsTPD.size()<<"\n";
    if (mSL_importer.HasRowCol())
    {
        tREAL8 aMinAngToZenith = 0.1;
        // search for 2 points with diff line/col to estimate steps
        long a1stPti = -1;
        for (size_t i=0; i<mSL_importer.mVectPtsTPD.size(); ++i)
        {
            auto & aPtAng = mSL_importer.mVectPtsTPD[i];
            if ((aPtAng.z()>mSL_importer.DistMinToExist()) && (fabs(fabs(aPtAng.y())-M_PI/2)>aMinAngToZenith))
            {
                if (a1stPti<0)
                    a1stPti = i;
                else {
                    if ((mSL_importer.mVectPtsCol[i] != mSL_importer.mVectPtsCol[a1stPti]) && (mSL_importer.mVectPtsLine[i] != mSL_importer.mVectPtsLine[a1stPti]))
                    {
                        auto & a1stPtAng = mSL_importer.mVectPtsTPD[a1stPti];
                        mSL_importer.mPhiStep = (aPtAng.y()-a1stPtAng.y())/(mSL_importer.mVectPtsLine[i]-mSL_importer.mVectPtsLine[a1stPti]);
                        mSL_importer.mThetaStep = (aPtAng.x()-a1stPtAng.x())/(mSL_importer.mVectPtsCol[i]-mSL_importer.mVectPtsCol[a1stPti]);
                        if (mSL_importer.mThetaStep>M_PI)
                            mSL_importer.mThetaStep-=2*M_PI;
                        if (mSL_importer.mThetaStep<-M_PI)
                            mSL_importer.mThetaStep+=2*M_PI;

                        mSL_importer.mPhiStart = a1stPtAng.y() - mSL_importer.mPhiStep * mSL_importer.mVectPtsLine[a1stPti];
                        mSL_importer.mThetaStart = a1stPtAng.x() - mSL_importer.mThetaStep * mSL_importer.mVectPtsCol[a1stPti];
                        StdOut() << "computeAngStartStep " << a1stPti << " " << i << " " << mSL_importer.mThetaStep << " " << mSL_importer.mPhiStep << " " << "\n";
                        break;
                    }
                }
            }
        }
        // theta step may be bad because of looping between any col. compute median of diff theta between col for several lines near the center
        // fill theta raster
        std::unique_ptr<cIm2D<tREAL4>> aRasterTheta;
        mSL_importer.fillRawRaster<tREAL4>(
            //[&aVectPtsTPD = mSL_importer.mVectPtsTPD](int i){auto aPtTPD = aVectPtsTPD[i];return aPtTPD.x();},
            [](int i, const void* ctx) {
                auto& importer = *static_cast<const cTLSImporter*>(ctx);
                return importer.mVectPtsTPD[i].x();
            },
            &mSL_importer,
            aRasterTheta);

        //aRasterTheta->DIm().ToFile("dbg_theta.tif");
        std::vector<tREAL8> aVdiffTheta;
        aVdiffTheta.reserve(mSL_importer.NbCol());
        int aY = mSL_importer.NbLine() / 2; // start at center
        while ((aY< mSL_importer.NbLine()*3./4.) && ((int)aVdiffTheta.size()<mSL_importer.NbCol()))
        {
            for (int aX=0;aX<mSL_importer.NbCol()-1;++aX)
            {
                auto & aTheta1 = aRasterTheta->DIm().GetV(cPt2di(aX,aY));
                auto & aTheta2 = aRasterTheta->DIm().GetV(cPt2di(aX+1,aY));
                if ((aTheta1!=0)&&(aTheta2!=0))
                    aVdiffTheta.push_back(aTheta2 - aTheta1);
            }
            aY++;
        }
        mSL_importer.mThetaStep = NonConstAvgWithoutExtr(aVdiffTheta);



        std::unique_ptr<cIm2D<tREAL4>> aRasterPhi;
        mSL_importer.fillRawRaster<tREAL4>(
            //[&aVectPtsTPD = mSL_importer.mVectPtsTPD](int i){auto aPtTPD = aVectPtsTPD[i];return aPtTPD.y();},
            [](int i, const void* ctx) {
                auto& importer = *static_cast<const cTLSImporter*>(ctx);
                return importer.mVectPtsTPD[i].y();
            },
            &mSL_importer,
            aRasterPhi);
        //aRasterPhi->DIm().ToFile("dbg_phi.tif");
        std::vector<tREAL8> aVdiffPhi;
        aVdiffPhi.reserve(mSL_importer.NbLine()*10);
        int aX = mSL_importer.NbCol() / 10;
        while (aX< mSL_importer.NbCol())
        {
            for (int aY=0;aY<mSL_importer.NbLine()-1;++aY)
            {
                auto & aPhi1 = aRasterPhi->DIm().GetV(cPt2di(aX,aY));
                auto & aPhi2 = aRasterPhi->DIm().GetV(cPt2di(aX,aY+1));
                if ((aPhi1!=0)&&(aPhi2!=0))
                    aVdiffPhi.push_back(aPhi2 - aPhi1);
            }
            aX += mSL_importer.NbCol() / 10;
        }
        mSL_importer.mPhiStep = NonConstAvgWithoutExtr(aVdiffPhi);


        StdOut() << "Steps from Row-Col: " << mSL_importer.mThetaStep << " " << mSL_importer.mPhiStep << "\n";

    } else {
        if (mSL_importer.AllPointsReturn())
        {
            mSL_importer.mPhiStart = mSL_importer.mVectPtsTPD.at(0).y();
            mSL_importer.mThetaStart = mSL_importer.mVectPtsTPD.at(0).x();
            mSL_importer.mPhiStep = mSL_importer.mVectPtsTPD.at(1).y() - mSL_importer.mVectPtsTPD.at(0).y();
            mSL_importer.mThetaStep = mThetaStepApprox; // keep previous estimation
            StdOut() << "computeAngStartStep3 phistep "<<mSL_importer.mPhiStep<<"\n";
        } else {
            // only phi, for 2 existant successive points (hope this is not on a change of col)
            for (size_t i=0; i<mSL_importer.mVectPtsTPD.size()-1; ++i)
            {
                if ((mSL_importer.mVectPtsTPD[i].z()>mSL_importer.DistMinToExist())
                    &&(mSL_importer.mVectPtsTPD[i+1].z()>mSL_importer.DistMinToExist()))
                {
                    mSL_importer.mPhiStart = mSL_importer.mVectPtsTPD.at(i).y();
                    mSL_importer.mThetaStart = NAN; // do it when line/col computed
                    mSL_importer.mPhiStep = mSL_importer.mVectPtsTPD.at(i+1).y() - mSL_importer.mVectPtsTPD.at(i).y();
                    mSL_importer.mThetaStep = NAN;
                    StdOut() << "computeAngStartStep3 phistep "<<mSL_importer.mPhiStep<<"\n";
                    break;
                }
            }
            //MMVII_INTERNAL_ASSERT_tiny(false, "No computeAngStartEnd() for sparse cloud for now")
        }
    }

    // fix theta start modulo
    while (mSL_importer.mThetaStart > M_PI)
        mSL_importer.mThetaStart -= 2*M_PI;
    while (mSL_importer.mThetaStart < -M_PI)
        mSL_importer.mThetaStart += 2*M_PI;

    StdOut() << "PhiStart: " << mSL_importer.mPhiStart << ", "
             << "PhiStep: " << mSL_importer.mPhiStep << ", "
             << "ThetaStart: " << mSL_importer.mThetaStart << ", "
             << "ThetaStep: " << mSL_importer.mThetaStep << "\n";
    StdOut() << "PhiEnd: " << mSL_importer.mPhiStart+(mSL_importer.mNbLine-1)*mSL_importer.mPhiStep << ", "
             << "ThetaEnd: " << mSL_importer.mThetaStep+(mSL_importer.mNbCol-1)*mSL_importer.mThetaStep << "\n";
}

void cAppli_ImportTLS::testLineColError()
{
    tREAL8 aMaxThetaError = -1.;
    tREAL8 aMaxPhiError = -1.;
    tREAL8 aMinAngToZenith = 0.1;
    for (size_t i=0; i<mSL_importer.mVectPtsTPD.size(); ++i)
    {
        auto & aPtAng = mSL_importer.mVectPtsTPD[i];
        if (aPtAng.z()<mSL_importer.DistMinToExist())
            continue;
        if (fabs(fabs(aPtAng.y())-M_PI/2)<aMinAngToZenith)
            continue; // no stats on points too close to undefined theta
        tREAL8 aTheta = mSL_importer.mVectPtsCol[i]*mSL_importer.mThetaStep + mSL_importer.mThetaStart;
        tREAL8 aPhi = mSL_importer.mVectPtsLine[i]*mSL_importer.mPhiStep + mSL_importer.mPhiStart;
        aTheta = toMinusPiPlusPi(aTheta, aPtAng.x());
        if (fabs(aTheta-aPtAng.x())>aMaxThetaError)
        {
            aMaxThetaError = fabs(aTheta-aPtAng.x());
            //StdOut() << i << " " << aPtAng <<" => " << mSL_importer.mVectPtsCol[i] << " " << mSL_importer.mVectPtsLine[i] << " " << aTheta << " " << aPhi << " => " << aMaxThetaError << " " << aMaxPhiError << "\n";
        }
        if (fabs(aPhi-aPtAng.y())>aMaxPhiError)
        {
            aMaxPhiError = fabs(aPhi-aPtAng.y());
            //StdOut() << i << " " << aPtAng <<" => " << mSL_importer.mVectPtsCol[i] << " " << mSL_importer.mVectPtsLine[i] << " " << aTheta << " " << aPhi << " => " << aMaxThetaError << " " << aMaxPhiError << "\n";
        }
    }
    StdOut() << "Max ang errors: " << aMaxThetaError << " " << aMaxPhiError <<"\n";
}


void cAppli_ImportTLS::fixLineColRasterDirections()
{
    // raster geometry is col to the right and lines to the bottom
    // raster lines correspond to scan lines if phi step is < 0
    // raster cols correspond to scan cols if theta step is < 0

    if (mSL_importer.mPhiStep > 0)
    {
        StdOut() << "Flip vertical\n";
        for (auto & aLine: mSL_importer.mVectPtsLine)
            aLine = mSL_importer.NbLine() -1 - aLine;
        // invert start and end
        mSL_importer.mPhiStart = mSL_importer.mPhiStart+(mSL_importer.mNbLine-1)*mSL_importer.mPhiStep;
        mSL_importer.mPhiStep = -mSL_importer.mPhiStep;
    }

    if (mSL_importer.mThetaStep > 0)
    {
        StdOut() << "Flip horizontal\n";
        for (auto & aCol: mSL_importer.mVectPtsCol)
            aCol = mSL_importer.NbCol() -1 - aCol;
        // invert start and end
        mSL_importer.mThetaStart = mSL_importer.mThetaStart+(mSL_importer.mNbCol-1)*mSL_importer.mThetaStep;
        mSL_importer.mThetaStep = -mSL_importer.mThetaStep;
    }

}

tREAL8 cAppli_ImportTLS::doVerticalize()
{
    StdOut() << "Verticalizing..." << std::endl;
    // estimate verticalization correction if scanner with compensator
    int aColChangeDetectorInPhistep = 100;
    int aNbPlanes = 20; // try to get several planes for instrument primariy axis estimation
    float aCorrectPlanePhiRange = 40*M_PI/180; // try to get points with this phi diff in a scanline
    int aColPlaneStep = mSL_importer.mNbCol / aNbPlanes;
    int aLineGoodRange = aCorrectPlanePhiRange/fabs(mPhiStepApprox);
    if (aLineGoodRange > mSL_importer.mNbLine*0.5)
        aLineGoodRange = mSL_importer.mNbLine*0.5; // for small scans, use full height

    int aTargetCol = 0; // the next we search for
    int aTargetLine = 0;
    float previousPhi = NAN;
    //tREAL8 previousTheta = NAN;
    int aCurrCol = 0;
    int aCurrLine = 0;
    std::vector<std::tuple<cPt3dr, cPt3dr, cPt3dr>> aVPtsPlanes; // list of triplets to find vertical planes
    cPt3df * aPtBottom = nullptr;
    cPt3df * aPtTop = nullptr;
    for (size_t i=0; i<mSL_importer.mVectPtsTPD.size(); ++i)
    {
        // TODO: factorize xyz points list to linecol!
        auto aPtAng = mSL_importer.mVectPtsTPD[i];
        if (aPtAng.z()<mSL_importer.DistMinToExist())
        {
            aCurrLine++;
            continue;
        }
        if (mSL_importer.AllPointsReturn())
            aCurrLine++;
        else
            aCurrLine = (aPtAng.y()-mSL_importer.mPhiStart)/fabs(mPhiStepApprox);

        if (-(aPtAng.y()-previousPhi)/mPhiStepApprox > aColChangeDetectorInPhistep)
        {
            aCurrCol++;
            aCurrLine=0;
        }
        //previousTheta = aPtAng.x();
        previousPhi = aPtAng.y();
        if (aCurrCol == aTargetCol)
        {
            if (!aPtBottom)
            {
                aPtBottom = &mSL_importer.mVectPtsXYZ[i];
                aTargetLine = aCurrLine + aLineGoodRange;
            }
            else if ((aCurrLine>aTargetLine)&&(!aPtTop))
            {
                aPtTop = &mSL_importer.mVectPtsXYZ[i];
                aVPtsPlanes.push_back( {cPt3dr(0.,0.,0.),ToR((*aPtBottom)/Norm2(*aPtBottom)), ToR((*aPtTop)/Norm2(*aPtTop))} );
                aPtBottom = nullptr;
                aPtTop = nullptr;
                aTargetCol = aCurrCol + aColPlaneStep;
            }
        }
    }

    std::vector<cPlane3D> aVPlanes;
    for (auto & [aP0,aP1,aP2] :aVPtsPlanes)
    {
        aVPlanes.push_back(cPlane3D::From3Point(aP0,aP1,aP2));
    }
    tSeg3dr aSegVert = cPlane3D::InterPlane(aVPlanes, 3);
    if (aSegVert.V12().z()<0)
        aSegVert.Swap(); // make sure to have a vector going up
    StdOut() << "Vert: " << aSegVert.V12() << "\n";

    mSL_importer.mVertRot = cRotation3D<tREAL8>::CompleteRON(aSegVert.V12(),2);

    // update xyz and tpd coordinates
    for (size_t i=0; i<mSL_importer.mVectPtsXYZ.size(); ++i)
    {
        mSL_importer.mVectPtsXYZ[i] = ToF(mSL_importer.mVertRot.Inverse(ToR(mSL_importer.mVectPtsXYZ[i])));
    }
    mSL_importer.convertToThetaPhiDist();
    // update line col
    computeLineCol();

    return mSL_importer.mVertRot.Angle();
}

void cAppli_ImportTLS::exportThetas(const std::string & aFileName, int aNbThetas, bool aCompareToCol)
{
    StdOut() << "Export thetas\n";
    // export thetas on several cols
    std::fstream file_thetas;
    file_thetas.open(aFileName, std::ios_base::out);
    long aTargetCol = 0; // the next we search for
    bool isFirstofCol = true;
    tREAL8 aThetaCol = 0.; // theta of first point
    for (size_t i=0; i<mSL_importer.mVectPtsXYZ.size(); ++i)
    {
        if ( mSL_importer.mVectPtsTPD[i].z()<mSL_importer.DistMinToExist())
            continue;
        if (mSL_importer.mVectPtsCol[i]==aTargetCol)
        {
            auto &aPtTPD = mSL_importer.mVectPtsTPD[i];
            if (isFirstofCol)
            {
                if (aCompareToCol)
                {
                    aThetaCol = mSL_importer.mThetaStart + mSL_importer.mThetaStep * aTargetCol;
                    aThetaCol = toMinusPiPlusPi(aThetaCol);
                    StdOut() <<  aPtTPD.x() << " " << aThetaCol << " " << aPtTPD.x() - aThetaCol << "\n";
                }
                else
                    aThetaCol = aPtTPD.x();
                isFirstofCol = false;
            }
            tREAL8 aError = aPtTPD.x() - aThetaCol;
            aError= toMinusPiPlusPi(aError);
            //file_thetas << mSL_importer.mVectPtsLine[i] << " " <<  <<"\n";
            file_thetas << aError <<" ";
        }
        if (mSL_importer.mVectPtsCol[i] > aTargetCol)
        {
            file_thetas << "\n";
            aTargetCol = mSL_importer.mVectPtsCol[i] + mSL_importer.mNbCol / aNbThetas;
            isFirstofCol = true;
            if (aTargetCol>mSL_importer.mNbCol)
                aTargetCol=mSL_importer.mNbCol;
        }
    }
    file_thetas << "\n";
    file_thetas.close();
}



int cAppli_ImportTLS::Exe()
{
    mPhProj.FinishInit();
    MMVII_INTERNAL_ASSERT_tiny((mDecimXY.x()>0) && (mDecimXY.y()>0),"Incorrect Decim argument "+ToStr(mDecimXY));

    int aScanCount=1;
    if (UCaseEqual(LastPostfix(mNameFile),"e57"))
    {
        aScanCount = mSL_importer.getNumberScansInE57(mNameFile);
    }

    MMVII_INTERNAL_ASSERT_tiny(aScanCount>0, "Error: No scan found in file")
    if (!IsInit(&mScanNames))
    {
        std::string aName="a";
        for (int aScanNum=0; aScanNum<aScanCount; aScanNum++)
        {
            mScanNames.push_back(aName);
            aName.at(0)++;
        }
    }

    MMVII_INTERNAL_ASSERT_tiny(aScanCount==(int)mScanNames.size(),
                               "Error: "+std::to_string(mScanNames.size())+
                               " scan names for "+std::to_string(aScanCount)+" scans")

    for (int aScanNum=0; aScanNum<aScanCount; aScanNum++)
    {
        importOneScan(aScanNum);
    }

    return EXIT_SUCCESS;
}

void cAppli_ImportTLS::importOneScan(int aScanNum)
{
    mSL_importer.read(mNameFile, aScanNum, false, mForceStructured, mStrInput2TLS, mForceGreenAsIntensity);

    if (mDistNoiseSigma!=0.)
    {
        // add noise on distances
        for (size_t i=0; i<mSL_importer.mVectPtsTPD.size(); ++i)
        {
            mSL_importer.mVectPtsTPD[i].z() = mSL_importer.mVectPtsTPD[i].z() + RandNormal(0.,mDistNoiseSigma);
        }
        mSL_importer.convertToXYZ();
    }


    MMVII_INTERNAL_ASSERT_tiny(!mSL_importer.mVectPtsXYZ.empty(),"Error reading "+mNameFile);
    if (mSL_importer.HasIntensity())
    {
        MMVII_INTERNAL_ASSERT_tiny(mSL_importer.mVectPtsXYZ.size()==mSL_importer.mVectPtsIntens.size(),"Error reading "+mNameFile);
    }

    size_t aNbShowSamples = 0;
    StdOut() << "Cartesian sample:\n";
    for (size_t i=0; (i<aNbShowSamples)&&(i<mSL_importer.mVectPtsXYZ.size()); ++i)
    {
        StdOut() << mSL_importer.mVectPtsXYZ.at(i);
        if (mSL_importer.HasIntensity())
            StdOut() << " " << mSL_importer.mVectPtsIntens.at(i);
        StdOut() << "\n";
    }
    StdOut() << "...\n";

    // check theta-phi :
    StdOut() << "Spherical sample:\n";
    for (size_t i=0; (i<aNbShowSamples)&&(i<mSL_importer.mVectPtsTPD.size()); ++i)
    {
        StdOut() << mSL_importer.mVectPtsTPD[i];
        if (mSL_importer.HasRowCol())
            StdOut() << " " << mSL_importer.mVectPtsLine[i] << " " << mSL_importer.mVectPtsCol[i];
        StdOut() << "\n";
    }
    StdOut() << "..." << std::endl;

    if (mSL_importer.HasRowCol())
    {
        computeAngStartStep();
    } else {
        estimatePhiStep();
        computeLineCol();
    }

    testLineColError();

    fixLineColRasterDirections();

    // export intensity image before decimation
    if (mSL_importer.HasIntensity())
    {
        std::unique_ptr<cIm2D<tU_INT1>> aRasterIntensityFull;
        std::string aRasterIntensityPath = cTLS::RasterIntensityPath(mStationName + "-" + mScanNames.at(aScanNum) + cTLS::GetIdSuffix());
        mSL_importer.fillRawRaster<tU_INT1>(
            [](int i, const void* ctx) -> tU_INT1 {
                auto& importer = *static_cast<const cTLSImporter*>(ctx);
                return importer.mVectPtsIntens[i]*255;
            },
            &mSL_importer,
            aRasterIntensityFull );
        aRasterIntensityFull->DIm().ToFile(mPhProj.DirTLSRasters()+aRasterIntensityPath);
    }

    mSL_importer.decimXY(mDecimXY);
    mThetaStepApprox *= mDecimXY.x();
    mPhiStepApprox *= mDecimXY.y();
    if (mDecimXY!=cPt2di(1,1))
        computeLineCol();
    computeAngStartStep(); // best results when having line col

    //exportThetas("thetas_before.txt", 20, false);

    if (mDoVerticalize)
    {
        tREAL8 aVertCorrection = doVerticalize();
        StdOut() << "VerticalCorrection: " << aVertCorrection << "\n";

        StdOut() << "Sample after verticalization:\n";
        for (size_t i=0; (i<1000)&&(i<mSL_importer.mVectPtsXYZ.size()); ++i)
        {
            StdOut() << mSL_importer.mVectPtsXYZ.at(i);
            if (mSL_importer.HasIntensity())
                StdOut() << " " << mSL_importer.mVectPtsIntens.at(i);
            StdOut() << "\n";
        }
        StdOut() << "...\n";

        StdOut() << "Spherical sample after verticalization:\n";
        for (size_t i=0; (i<1000)&&(i<mSL_importer.mVectPtsTPD.size()); ++i)
        {
            StdOut() << mSL_importer.mVectPtsTPD[i];
            StdOut() << "\n";
        }
        StdOut() << "...\n";
    }
/*
    // export clouds for debug
    #include <fstream>
    std::fstream file1;
    file1.open("cloud.xyz", std::ios_base::out);
    std::fstream file2;
    file2.open("cloud_norm.xyz", std::ios_base::out);
    int aNbThetas = 10;
    int aTargetCol = 0; // the next we search for
    for (size_t i=0; i<mSL_importer.mVectPtsXYZ.size(); ++i)
    {
        if (mSL_importer.mVectPtsCol[i]==aTargetCol)
        {
            int r = 127 + 127 * sin(i/1000. + 0*M_PI/3);
            int g = 127 + 127 * sin(i/1000. + 1*M_PI/3);
            int b = 127 + 127 * sin(i/1000. + 2*M_PI/3);

            auto &aPt = mSL_importer.mVectPtsXYZ[i];
            auto norm = Norm2(aPt);
            file1 << aPt.x() << " " << aPt.y() << " " << aPt.z() << " " << r << " " << g << " " << b << "\n"; //i << " " << aTriangulation3DXYZ.KthPtsPtAttribute(i) << "\n";
            file2 << aPt.x()/norm << " " << aPt.y()/norm << " " << aPt.z()/norm << " " << r << " " << g << " " << b << "\n"; //<< i << " " << aTriangulation3DXYZ.KthPtsPtAttribute(i) << "\n";
        }
        if (mSL_importer.mVectPtsCol[i] > aTargetCol)
            aTargetCol = mSL_importer.mVectPtsCol[i] + mSL_importer.mNbCol / aNbThetas;
    }
    file2.close();
    file1.close();

    exportThetas("thetas_after.txt", 20, true);


    // export line/col stats
    file1.open("stats.txt", std::ios_base::out);
    long prev_col = -1;
    long nb_pts_in_col = 0;
    for (size_t i=0; i<mSL_importer.mVectPtsXYZ.size(); ++i)
    {
        if (mSL_importer.mVectPtsCol[i]!=prev_col)
        {
            if (prev_col>=0)
                file1 << prev_col << " " << nb_pts_in_col <<"\n";
            prev_col = mSL_importer.mVectPtsCol[i];
            nb_pts_in_col = 0;
        }
        ++nb_pts_in_col;
    }
    file1.close();
*/

    mSL_importer.ComputeAggregatedAngles();

    // create sensor from imported data
    std::string aScanName = cTLS::IdFromStationAndScan(mStationName, mScanNames.at(aScanNum));
    // find PP: image of the (Oz) axis
    cPt3dr aOxAxisCam3D = {0.,0.,1.};  // axis 1,0,0 in TLS frame, to get PP
    cPt2dr aOxAxisAngles = mSL_importer.Cam3DtoRasterAngle(aOxAxisCam3D);
    std::cout<< aOxAxisAngles.y()<<" approx "
             << mSL_importer.LocalPhiToLineApprox(aOxAxisAngles.y())
              <<" precise "
              << mSL_importer.LocalPhiToLinePrecise(aOxAxisAngles.y()) <<"\n";
    std::cout << "X axis Cam3D " << aOxAxisCam3D << ", angles: " << aOxAxisAngles << ", in pixels: "
              << mSL_importer.LocalThetaToColPrecise(aOxAxisAngles.x()) << " "
              << mSL_importer.LocalPhiToLinePrecise(aOxAxisAngles.y()) << "\n";
    float aOxCol = mSL_importer.LocalThetaToColPrecise(aOxAxisAngles.x());
    float aOxLine =  mSL_importer.LocalPhiToLinePrecise(aOxAxisAngles.y());
    if (std::isnan(aOxCol))
        aOxCol = mSL_importer.LocalThetaToColApprox(aOxAxisAngles.x());
    if (std::isnan(aOxLine))
        aOxLine = mSL_importer.LocalPhiToLineApprox(aOxAxisAngles.y());
    cPt2dr aPP(aOxCol, aOxLine);

    //find F: scale from angle to pixels
    tREAL8 aFx = 1./fabs(mSL_importer.mThetaStep); //TODO: add polynomial disto for different angular steps
    //tREAL8 aFy = 1./fabs(mSL_importer.mPhiStep);

    StdOut()<<"Angular steps: "<<fabs(mSL_importer.mThetaStep) << " " << fabs(mSL_importer.mPhiStep)<<"\n";
    if (fabs((fabs(mSL_importer.mPhiStep)-fabs(mSL_importer.mThetaStep))/mSL_importer.mPhiStep)>1e-2)
        StdOut() << "Warning: different steps in theta and phi are not well supported yet!\n";
    //MMVII_INTERNAL_ASSERT_tiny(fabs((fabs(mSL_importer.mPhiStep)-fabs(mSL_importer.mThetaStep))/mSL_importer.mPhiStep)<1e-2,
    //                           "Error: different steps in theta and phi are not supported yet!");

    // make PP in [0;2pi]
    tREAL8 aW2piInPixels = (1./aFx)*2*M_PI;
    if (aPP.x() >= aW2piInPixels) aPP.x() -= aW2piInPixels;
    if (aPP.x() < 0.) aPP.x() += aW2piInPixels;

    StdOut()<<"Final PP: "<<aPP<<"\n";

    cPerspCamIntrCalib* aCalib = cPerspCamIntrCalib::SimpleCalib(
                                        cPerspCamIntrCalib::SharedCalibPrefixName()
                                            + "_" + cTLS::PrefixName()
                                            + "-" + aScanName, eProjPC::eEquiRect,
                                        cPt2di(mSL_importer.NbCol(), mSL_importer.NbLine()),
                                        cPt3dr(aPP.x(),aPP.y(),aFx), // use theta step, more precise?
                                        cPt3di(0,0,0));

    cTLS aSL_data(aScanName, mStationName, mScanNames.at(aScanNum),
                          cIsometry3D<tREAL8>({}, cRotation3D<tREAL8>::Identity()),
                          aCalib, mSL_importer.RotInput2Raster(), mSigma, mPhProj.DirTLSRasters());

    aSL_data.FillRasters(mSL_importer);

    aSL_data.FilterIntensity(mSL_importer, mIntensityMinMax[0], mIntensityMinMax[1]);
    aSL_data.FilterDistance(mDistanceMinMax[0], mDistanceMinMax[1]);
    if (mIncidenceMin>0)
        aSL_data.FilterIncidence(mSL_importer, M_PI/2-mIncidenceMin);
    aSL_data.MaskBuffer(mSL_importer, mSL_importer.mPhiStep*mMaskBufferSteps, mPhProj.DirTLSRasters());
    //aSL_data.SelectPatchCenters2(mNbPatches);
    //aSL_data.MakeVisu(mPhProj);

    aSL_data.SaveRasters(mSL_importer, mPhProj.DirTLSRasters());
    aSL_data.ToFile(mPhProj.DirTLSRasters() + aSL_data.NameOriStd());
    mSL_importer.MakeIdImage(aSL_data.NameImage());

    if (mSL_importer.ReadPose().has_value())
    {
        SaveInFile(mSL_importer.ReadPose().value(),
                   mSL_importer.DefaultPoseName(mPhProj.DirTLSRasters(),aSL_data.NameImage()));
    }

    // check scan normals
    /*auto aInterp  = cDiffInterpolator1D::AllocFromNames({"Linear"});
    int step=10;
    for (int y=step/2; y<mSL_importer.NbLine()-step/2; y+=step)
        for (int x=step/2; x<mSL_importer.NbCol()-step/2; x+=step)
        {
            cPt2dr aPt(x,y);
            //aSL_data.Image2NormalInstr(aPt, *aInterp);
        }
    aSL_data.Image2NormalInstr(cPt2dr(mSL_importer.NbCol()/2, mSL_importer.NbLine()/2), *aInterp);
    aSL_data.Image2NormalInstr(cPt2dr(mSL_importer.NbCol()/2+1, mSL_importer.NbLine()/2), *aInterp);
    aSL_data.Image2NormalInstr(cPt2dr(mSL_importer.NbCol()/2, mSL_importer.NbLine()/2+1), *aInterp);
    delete aInterp;
    */

    //aSL_data.ToPly("Out_filtered.ply", true);
    delete aCalib;
}

std::vector<cOneHelpSampleCmp>  cAppli_ImportTLS::Samples() const
{
    return
        {

        };
}


tMMVII_UnikPApli Alloc_ImportTLS(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
    return tMMVII_UnikPApli(new cAppli_ImportTLS(aVArgs,aSpec));
}

cSpecMMVII_Appli  TheSpec_ImportTLS
    (
        "ImportTLS",
        Alloc_ImportTLS,
        "Import static scan cloud point into instrument raster geometry",
        {eApF::Cloud},
        {eApDT::Ply},
        {eApDT::TLS},
        __FILE__
        );








/* ********************************************************** */
/*                                                            */
/*                     cAppli_InitTLS                      */
/*                                                            */
/* ********************************************************** */

class cAppli_InitTLS : public cMMVII_Appli
{
public :
    cAppli_InitTLS(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec);
    int Exe() override;
    cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override ;
    cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override ;

    std::vector<cOneHelpSampleCmp>  Samples() const override;
    tPoseR poseFromXYZ();
    tPoseR poseFromXYZv4();
    tPoseR poseFromMat4x4(bool aInverse);
    tPoseR poseFromGCP(const std::vector<cTLS *> &aVScans);

private :
    cPhotogrammetricProject  mPhProj;

    // Mandatory Arg
    std::string              mNameFileTLSId;

    // Optional Arg
    int                      mNbPatches;
    std::string              mPoseXYZFilename;     ///< give a Comp3Dv5 XYZ file
    std::string              mPoseXYZv4Filename;   ///< give a Comp3Dv4 XYZ file
    bool                     mSupposeVerticalized = false; ///< need only 2 GCP for approx init
    std::string              mSupMaskFilename;     ///< a suplementary mask for patch detection
    bool                     mIsPoseId;            ///< set pose to identity
    std::string              mPoseMat4x4Filename;  ///< give a 4x4 matrix text file name
    bool                     mPoseMat4x4Inverse;   ///< if the matrix given has to be inverted
    cPt2di                   mPatchesOffset;       ///< to randomize patches distrib
};

cAppli_InitTLS::cAppli_InitTLS(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec) :
    cMMVII_Appli    (aVArgs,aSpec),
    mPhProj         (*this),
    mNbPatches      (5000),
    mIsPoseId       (false),
    mPoseMat4x4Inverse(false),
    mPatchesOffset  (0,0)
{
}

cCollecSpecArg2007 & cAppli_InitTLS::ArgObl(cCollecSpecArg2007 & anArgObl)
{
    return anArgObl
           <<  Arg2007(mNameFileTLSId ,"Name of one TLS scan input file from a given station",{eTA2007::FileTLS})
           <<  mPhProj.DPOrient().ArgDirOutMand()
        ;
}

cCollecSpecArg2007 & cAppli_InitTLS::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
    return    anArgOpt
           << AOpt2007(mNbPatches,"NbPatches","Approx nb patches to make",{{eTA2007::HDV}})
           << AOpt2007(mPoseXYZFilename,"PoseXYZ","Set initial pose from a Comp3D .xyz file",{{eTA2007::FileAny}})
           << AOpt2007(mPoseXYZv4Filename,"PoseXYZv4","Set initial pose from a Comp3D v4 .xyz file",{{eTA2007::FileAny}})
           << AOpt2007(mIsPoseId,"PoseId","Set initial pose to Id",{{eTA2007::HDV}})
           << AOpt2007(mPoseMat4x4Filename,"PoseMat4x4","Set initial pose from a 4x4 matrix text file",{{eTA2007::FileAny}})
           << AOpt2007(mPoseMat4x4Inverse,"InvMat4x4","Invert pose from 4x4 matrix",{{eTA2007::HDV}})
           << mPhProj.DPGndPt3D().ArgDirInOpt("GCP3D","GCPs 3D coords")
           << mPhProj.DPGndPt2D().ArgDirInOpt("GCP2D","GCPs 3D coords")
           << AOpt2007(mSupposeVerticalized,"SupposeVerticalized","Initialize supposing verticalized station (only 2 GCP needed)",{{eTA2007::HDV}})
           << AOpt2007(mSupMaskFilename,"SupMask","Supplementary mask for patch selection",{{eTA2007::FileImage}})
           << AOpt2007(mPatchesOffset,"Offset","Patches raster offset, to randomize distribution",{{eTA2007::HDV}})
        ;
}


tPoseR cAppli_InitTLS::poseFromGCP(const std::vector<cTLS*> & aVScans)
{
    StdOut() << "Pose from GCP\n";

    std::vector<cPt3dr> aVectPtsGnd, aVectPtsInstr;

    for (auto & aScan: aVScans)
    {
        auto aId = aScan->NameImage();
        cSetMesGndPt  aSetMes;
        cSet2D3D      aSet23;
        mPhProj.LoadGCP3D(aSetMes);


        mPhProj.LoadIm(aSetMes,aId,nullptr,aScan);

        aSetMes.ExtractMes1Im(aSet23,aId);

        for (auto & aPair : aSet23.Pairs())
        {
            // TODO: use distance from target detection?
            tREAL4 aMesDistance = aScan->Image2Distance(aPair.mP2);
            if (aMesDistance == 0.)
                continue; // eliminated, even if 2D may be used...
            aVectPtsInstr.push_back(aScan->Image2Camera3D(aPair.mP2));
            aVectPtsGnd.push_back(aPair.mP3);

            if (mSupposeVerticalized) // add a point 1m above
            {
                aVectPtsInstr.push_back(aScan->Image2Camera3D(aPair.mP2) + cPt3dr(0.,-1.,0.));
                aVectPtsGnd.push_back(aPair.mP3 + cPt3dr(0.,0.,1.));
            }
        }
    }

    StdOut() << "Found "<< (mSupposeVerticalized?aVectPtsInstr.size()/2:aVectPtsInstr.size()) <<" measurements\n";

    for (unsigned int aI=0;aI<aVectPtsInstr.size();aI++)
        std::cout<<aVectPtsGnd[aI]<<"  "<<aVectPtsInstr[aI]<<"\n";

    if (aVectPtsInstr.size()< 3)
    {
        MMVII_INTERNAL_ASSERT_User
            (false,eTyUEr::eUnClassedError,"Not enough points pairs for space resection!");
    }

    auto anIso = RobustIsometry(aVectPtsInstr, aVectPtsGnd);

    tPoseR aForcedPose;
    aForcedPose.Rot() = anIso.Rot();
    aForcedPose.Tr() = anIso.Tr(); //-(anIso.Rot().Mat().Transpose()*anIso.Tr());

    cWeightAv<tREAL8,tREAL8> aWeightedSqRes;
    for (size_t i=0; i<aVectPtsInstr.size(); ++i)
    {
        aWeightedSqRes.Add(1.,Norm2(aVectPtsGnd[i]-anIso.Value(aVectPtsInstr[i])));
        if (mSupposeVerticalized)
            ++i; //skip half mes
    }
    StdOut() << "Isometry residual: " << std::sqrt(aWeightedSqRes.Average())<<"m\n";

    return aForcedPose;
}


tPoseR cAppli_InitTLS::poseFromMat4x4(bool aInverse)
{
    StdOut() << "Pose from 4x4 Mat file\n";
    /* file format :
 r11 r12 r13 t1
 r21 r22 r23 t2
 r31 r32 r33 t3
  0   0   0  1
     */

    std::ifstream aMatfile(mPoseMat4x4Filename);
    MMVII_INTERNAL_ASSERT_tiny(aMatfile.is_open(),"Error opening "+mPoseMat4x4Filename);
    std::string aLine;
    tREAL8 x,y,z, t;
    cPt3dr aT;
    cPt3dr aR1, aR2, aR3;
    {
        std::getline(aMatfile, aLine);
        std::istringstream iss(aLine);
        iss >> x >> y >> z >> t;
        aR1 = {x, y, z};
        aT.x() = t;
    }
    {
        std::getline(aMatfile, aLine);
        std::istringstream iss(aLine);
        iss >> x >> y >> z >> t;
        aR2 = {x, y, z};
        aT.y() = t;
    }
    {
        std::getline(aMatfile, aLine);
        std::istringstream iss(aLine);
        iss >> x >> y >> z >> t;
        aR3 = {x, y, z};
        aT.z() = t;
    }
    {
        std::getline(aMatfile, aLine);
        std::istringstream iss(aLine);
        iss >> x >> y >> z >> t;
        MMVII_INTERNAL_ASSERT_tiny( (Norm2(cPt3dr(x, y, z))<1e-10) && (fabs(t-1.)<1e-10),
                                   "Error reading last line, should be 0 0 0 1, got: '"+aLine+"'");
    }
    MMVII_INTERNAL_ASSERT_tiny(!aMatfile.bad(),"Error reading "+mPoseMat4x4Filename);

    cRotation3D<tREAL8> aRotTLS2MM = cRotation3D<tREAL8>::RotFromCanonicalAxes("k-i-j");

    auto aRot = cRotation3D<tREAL8>({aR1.x(), aR2.x(), aR3.x()},
                                    {aR1.y(), aR2.y(), aR3.y()},
                                    {aR1.z(), aR2.z(), aR3.z()}, true);


    if (aInverse)
    {
        aRot = aRot.MapInverse();
        aT = aRot.Value(-aT);
    }

    tPoseR aForcedPose;
    aForcedPose.Rot() = (aRotTLS2MM * aRot).MapInverse();
    aForcedPose.Tr() = aRot.Inverse(-aT);

    return aForcedPose;
}


tPoseR cAppli_InitTLS::poseFromXYZv4()
{
    StdOut() << "Pose from XYZ file\n";
    /*The rotation is given from ground to TLS frame. Has to be converted to MM camera frame
     *
     * Comp3D v4 .XYZ file format :

CT195	-8.901	-24.577	2.187	0.005
[...]
CT197	3.580	-3.306	5.238	0.001
*  Station    : L501
*       161.372      105.956      103.162
*     0.9212456    0.3874123    0.0349027
*    -0.3125547    0.7906675   -0.5264547
*    -0.2315515    0.4740851    0.8494865
[...]

     */

    std::ifstream aXYZfile(mPoseXYZv4Filename);
    MMVII_INTERNAL_ASSERT_tiny(aXYZfile.is_open(),"Error opening "+mPoseXYZv4Filename);
    std::string aLine;
    while (std::getline(aXYZfile, aLine)) {
        if (aLine.find("  Station    : ") != std::string::npos) {
            break;
        }
    }
    tREAL8 x,y,z;
    std::string tmp;
    cPt3dr aT;
    cPt3dr aR1, aR2, aR3;
    {
        std::getline(aXYZfile, aLine);
        std::istringstream iss(aLine);
        iss >> tmp >> x >> y >> z;
        aT = {x, y, z};
    }
    {
        std::getline(aXYZfile, aLine);
        std::istringstream iss(aLine);
        iss >> tmp >> x >> y >> z;
        aR1 = {x, y, z};
    }
    {
        std::getline(aXYZfile, aLine);
        std::istringstream iss(aLine);
        iss >> tmp >> x >> y >> z;
        aR2 = {x, y, z};
    }
    {
        std::getline(aXYZfile, aLine);
        std::istringstream iss(aLine);
        iss >> tmp >> x >> y >> z;
        aR3 = {x, y, z};
    }
    MMVII_INTERNAL_ASSERT_tiny(aXYZfile.good(),"Error reading "+mPoseXYZv4Filename);

    cRotation3D<tREAL8> aRotTLS2MM = cRotation3D<tREAL8>::RotFromCanonicalAxes("k-i-j");

    tPoseR aForcedPose;
    aForcedPose.Tr() = aT;
    aForcedPose.Rot() =
        (aRotTLS2MM *
         cRotation3D<tREAL8>({aR1.x(), aR2.x(), aR3.x()},
                             {aR1.y(), aR2.y(), aR3.y()},
                             {aR1.z(), aR2.z(), aR3.z()}, true)
         ).MapInverse();
    return aForcedPose;
}


tPoseR cAppli_InitTLS::poseFromXYZ()
{
    StdOut() << "Pose from XYZ file\n";
    /*The rotation is given from ground to TLS frame. Has to be converted to MM camera frame
     *
     * Comp3D .XYZ file format :

CT195	-8.901	-24.577	2.187	0.005
[...]
CT197	3.580	-3.306	5.238	0.001
**!  Station    : L01
*  S =             104.7634 102.3907 97.8046
*            -0.8624946      -0.5060662       0.0000281
*  R =        0.5060662      -0.8624946       0.0000021
*             0.0000232       0.0000161       1.0000000
****  instr = R.(global-S) <=> global = R'.instr +S  ****
****  here global frame is in cartesian  ****
[...]

     */

    std::ifstream aXYZfile(mPoseXYZFilename);
    MMVII_INTERNAL_ASSERT_tiny(aXYZfile.is_open(),"Error opening "+mPoseXYZFilename);
    std::string aLine;
    while (std::getline(aXYZfile, aLine)) {
        if (aLine.find("**!") != std::string::npos) {
            break;
        }
    }
    tREAL8 x,y,z;
    std::string tmp;
    cPt3dr aT;
    cPt3dr aR1, aR2, aR3;
    {
        std::getline(aXYZfile, aLine);
        MMVII_INTERNAL_ASSERT_tiny(aLine.find("*  S =") != std::string::npos,"Error reading "+mPoseXYZFilename);
        std::istringstream iss(aLine);
        iss >> tmp >> tmp >> tmp >> x >> y >> z;
        aT = {x, y, z};
    }
    {
        std::getline(aXYZfile, aLine);
        std::istringstream iss(aLine);
        iss >> tmp >> x >> y >> z;
        aR1 = {x, y, z};
    }
    {
        std::getline(aXYZfile, aLine);
        std::istringstream iss(aLine);
        iss >> tmp >> tmp >> tmp >> x >> y >> z;
        aR2 = {x, y, z};
    }
    {
        std::getline(aXYZfile, aLine);
        std::istringstream iss(aLine);
        iss >> tmp >> x >> y >> z;
        aR3 = {x, y, z};
    }
    MMVII_INTERNAL_ASSERT_tiny(aXYZfile.good(),"Error reading "+mPoseXYZFilename);

    cRotation3D<tREAL8> aRotTLS2MM = cRotation3D<tREAL8>::RotFromCanonicalAxes("k-i-j");

    tPoseR aForcedPose;
    aForcedPose.Tr() = aT;
    aForcedPose.Rot() =
        (aRotTLS2MM *
         cRotation3D<tREAL8>({aR1.x(), aR2.x(), aR3.x()},
                             {aR1.y(), aR2.y(), aR3.y()},
                             {aR1.z(), aR2.z(), aR3.z()}, true)
         ).MapInverse();
    return aForcedPose;
}

int cAppli_InitTLS::Exe()
{
    mPhProj.FinishInit();
    // search file with regex
    auto aVFiles = GetFilesFromDir(".",AllocRegex(mNameFileTLSId));
    StdOut()<<"Files found: ";
    for (auto & aFile:aVFiles)
        StdOut()<<aFile<<" ";
    StdOut()<<"\n";

    // split by Id
    std::set<std::string> aSetRegexStations;
    for (auto & aFile:aVFiles)
    {
        std::string aIdRegex = cTLS::AllScansRegexFromStation(aFile, mPhProj);
        aSetRegexStations.insert(aIdRegex);
    }

    StdOut()<<"Detected TLS stations: ";
    for (auto & aIdRegex:aSetRegexStations)
    {
        StdOut()<<aIdRegex<<" ";
    }
    StdOut()<<"\n";

    MMVII_INTERNAL_ASSERT_tiny(
        (aSetRegexStations.size()<2) || !(IsInit(&mPoseXYZFilename) || IsInit(&mPoseXYZv4Filename)),
        "Multiple TLS stations initialization for XYZ file is not allowed (since you gave only one file...)");

    for (auto & aIdRegex:aSetRegexStations)
    {
        StdOut() << "Initializing TLS station /"<<aIdRegex<<"/...\n";
        auto aVId = GetFilesFromDir(".",AllocRegex(aIdRegex));
        StdOut() << "Used scans for this station: ";
        for (auto & aId: aVId)
            StdOut() << aId << " ";
        StdOut() << "\n";

        tPoseR aForcedPose(tPoseR::Identity());
        bool aIsForcedPoseInit = false;
        std::vector<cTLS*> aVScans;

        for (auto & aId: aVId)
        {
            auto aTLSOriFile = mPhProj.DirTLSRasters() +  cTLS::NameFromId(aId,true);
            auto aScan = cTLS::FromFile(aTLSOriFile, mPhProj.DirTLSRasters(), false);
            aVScans.push_back(aScan);

            // try to read pose from cloud file
            std::string aInputPoseFileName = cTLSImporter::DefaultPoseName(mPhProj.DirTLSRasters(),aScan->NameImage());
            if (ExistFile(aInputPoseFileName))
            {
                StdOut() << "Found a pose from cloud file "<<aId<<".\n";
                ReadFromFile(aForcedPose, aInputPoseFileName);
                aIsForcedPoseInit = true;
            }
        }

        // read pose file to crash quickly if error
        if (IsInit(&mPoseXYZFilename))
        {
            MMVII_INTERNAL_ASSERT_tiny(!IsInit(&mPoseXYZv4Filename),"Please choose between XYZ and XYZv4!");
            StdOut() << "Read XYZ pose file: " << mPoseXYZFilename << std::endl;
            aForcedPose = poseFromXYZ();
            aIsForcedPoseInit = true;
        }
        if (IsInit(&mPoseXYZv4Filename))
        {
            StdOut() << "Read XYZ v4 pose file: " << mPoseXYZv4Filename << std::endl;
            aForcedPose = poseFromXYZv4();
            aIsForcedPoseInit = true;
        }

        MMVII_INTERNAL_ASSERT_tiny(
            (!IsInit(&mPoseMat4x4Inverse)) || IsInit(&mPoseMat4x4Filename), // inv => 4x4file
            "Error: can not inverse 4x4 Mat if not given.");
        if (IsInit(&mPoseMat4x4Filename))
        {
            StdOut() << "Read 4x4 Mat pose file: " << mPoseMat4x4Filename << std::endl;
            aForcedPose = poseFromMat4x4(IsInit(&mPoseMat4x4Inverse)?mPoseMat4x4Inverse:false);
            aIsForcedPoseInit = true;
        }

        MMVII_INTERNAL_ASSERT_tiny(
            mPhProj.DPGndPt3D().DirInIsInit() == mPhProj.DPGndPt2D().DirInIsInit(),
            "Error: needs GCP3D and GCP2D for init from GCP");

        if (mPhProj.DPGndPt3D().DirInIsInit() && mPhProj.DPGndPt2D().DirInIsInit())
        {
            aForcedPose = poseFromGCP(aVScans);
            aIsForcedPoseInit = true;
        }

        if (IsInit(&mIsPoseId))
        {
            StdOut() << "Pose is set to Identity" << std::endl;
            aForcedPose.Tr() = {0.,0.,0.};
            aForcedPose.Rot() = cRotation3D<tREAL8>::RotFromCanonicalAxes("k-i-j").MapInverse();
            aIsForcedPoseInit = true;
        }

        for (auto & aScan: aVScans)
        {
            if (aIsForcedPoseInit)
            {
                aScan->SetPose(aForcedPose);
            } else {
                MMVII_INTERNAL_ASSERT_tiny(false, "Needs at least one pose source");
            }

            std::unique_ptr<cIm2D<tU_INT1>> aSupMask;

            if (IsInit(&mSupMaskFilename))
                aSupMask= std::make_unique<cIm2D<tU_INT1>>(cIm2D<tU_INT1>::FromFile(mSupMaskFilename));


            if (mNbPatches>0)
            {
                //mLidar->SelectPatchCenters2(mNbPatches, aSupMask?&aSupMask->DIm():nullptr);
                aScan->SelectPatchCenters3(mNbPatches, aSupMask?&aSupMask->DIm():nullptr, mPatchesOffset);
            }

            aScan->MakeVisu(mPhProj);

            aScan->ToFile(mPhProj.DPOrient().FullDirOut() + aScan->NameOriStd());

            delete aScan;
        }
    }
    return EXIT_SUCCESS;
}

std::vector<cOneHelpSampleCmp>  cAppli_InitTLS::Samples() const
{
    return
        {

        };
}


tMMVII_UnikPApli Alloc_InitTLS(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
    return tMMVII_UnikPApli(new cAppli_InitTLS(aVArgs,aSpec));
}

cSpecMMVII_Appli  TheSpec_InitTLS
    (
        "InitTLS",
        Alloc_InitTLS,
        "Set TLS pose and update patches",
        {eApF::Cloud},
        {eApDT::TLS},
        {eApDT::Ori},
        __FILE__
        );






/* ********************************************************** */
/*                                                            */
/*                      cAppli_ExportTLS                      */
/*                                                            */
/* ********************************************************** */

class cAppli_ExportTLS : public cMMVII_Appli
{
public :
    cAppli_ExportTLS(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec);
    int Exe() override;
    cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override ;
    cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override ;

    std::vector<cOneHelpSampleCmp>  Samples() const override;

private :
    cPhotogrammetricProject  mPhProj;
    cTLS* mLidar;

    // Mandatory Arg
    std::string              mNameFileTLSId;

    // Optional Arg
    bool                     mRemovedCurrentMaskedPoints; ///< do not add current masked points to export
    std::string              mSupMaskFilename;            ///< a suplementary mask to remove points
    std::string              mOutFilename;
    cPt2di                   mCropStart;                  ///< Start point to crop scan in raster coords
    cPt2di                   mCropEnd;                    ///< End point to crop scan in raster coords

};

cAppli_ExportTLS::cAppli_ExportTLS(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec) :
    cMMVII_Appli    (aVArgs,aSpec),
    mPhProj         (*this),
    mLidar          (nullptr),
    mRemovedCurrentMaskedPoints (false)
{
}

cCollecSpecArg2007 & cAppli_ExportTLS::ArgObl(cCollecSpecArg2007 & anArgObl)
{
    return anArgObl
           <<  Arg2007(mNameFileTLSId ,"Name of TLS Input File",{eTA2007::FileTLS})
        ;
}

cCollecSpecArg2007 & cAppli_ExportTLS::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
    return    anArgOpt
           << AOpt2007(mRemovedCurrentMaskedPoints,"RemoveMasked","Removed currently masked points",{{eTA2007::HDV}})
           << AOpt2007(mSupMaskFilename,"SupMask","Supplementay mask for export",{{eTA2007::FileImage}})
           << AOpt2007(mOutFilename,"OutFilename","Output file name")
           << AOpt2007(mCropStart,"CropStart","Crop in raster coordinates - start point")
           << AOpt2007(mCropEnd,"CropEnd","Crop in raster coordinates - end point+1")
           //<< mPhProj.DPOrient().ArgDirInOpt("Ori","Add ori to e57")
        ;
}



int cAppli_ExportTLS::Exe()
{
    mPhProj.FinishInit();

    MMVII_INTERNAL_ASSERT_always(IsInit(&mCropStart) == IsInit(&mCropEnd),
                               "Crop start and end must be given")

    if (!IsInit(&mCropStart))
    {
        mCropStart=cPt2di(0,0);
        mCropEnd=cPt2di(-1,-1);
    }
    if (mPhProj.DPOrient().DirInIsInit())
        mLidar = mPhProj.ReadTLS(mNameFileTLSId,false, false);
    else
    {
        auto aTLSOriFile = mPhProj.DirTLSRasters() +  cTLS::NameFromId(mNameFileTLSId,true);
        mLidar = cTLS::FromFile(aTLSOriFile, mPhProj.DirTLSRasters(), false);
    }
    if (!IsInit(&mOutFilename))
        mOutFilename = mNameFileTLSId + ".ply";

    mLidar->ToPly(mOutFilename,mCropStart,mCropEnd,mRemovedCurrentMaskedPoints,mSupMaskFilename);

    delete mLidar;
    return EXIT_SUCCESS;
}

std::vector<cOneHelpSampleCmp>  cAppli_ExportTLS::Samples() const
{
    return
        {

        };
}


tMMVII_UnikPApli Alloc_ExportTLS(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
    return tMMVII_UnikPApli(new cAppli_ExportTLS(aVArgs,aSpec));
}

cSpecMMVII_Appli  TheSpec_ExportTLS
    (
        "ExportTLS",
        Alloc_ExportTLS,
        "Export TLS raster as point cloud",
        {eApF::Cloud},
        {eApDT::TLS},
        {eApDT::Ply},
        __FILE__
        );



}; // MMVII

