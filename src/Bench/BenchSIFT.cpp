#include "MMVII_DeclareAllCmd.h"
#include "MMVII_DeclareCste.h"
#include "MMVII_Bench.h"
#include "MMVII_Geom2D.h"
#include "MMVII_Image2D.h"
#include "MMVII_Interpolators.h"
#include "MMVII_Mappings.h"
#include "MMVII_MeasuresIm.h"
#include "MMVII_Random.h"
#include "MMVII_Sys.h"
#include "MMVII_Sensor.h"
#include "MMVII_2Include_Serial_Tpl.h"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>

/** \file BenchSIFT.cpp
    \brief Non regression bench of the commands SIFT, MatchSIFT, MatchSIFTOneIm and MatchSIFTSet.

    A random image is generated, the other images are deduced from it by random 2D similarities
    (scale in [0.5,2], any rotation, no noise : the bench is a non regression test, not an evaluation
    of the algorithm). After SIFT + MatchSIFTSet, the tie points of each pair of images must verify the
    similarity linking the two images.
*/

namespace MMVII
{

namespace
{
namespace fs = std::filesystem;

/// Content of the command file written by TieP-SIFTPCar
struct cSiftCmdBench
{
    std::string mCommand;
    double      mTime = -1;
    int         mNbPts = -1;
};

void AddData(const cAuxAr2007 & anAux,cSiftCmdBench & anInfo)
{
    MMVII::AddData(cAuxAr2007("Command",anAux),anInfo.mCommand);
    MMVII::AddData(cAuxAr2007("Time",anAux),anInfo.mTime);
    MMVII::AddData(cAuxAr2007("NbPts",anAux),anInfo.mNbPts);
}

/// Change the current directory during the life of the object (same role as the class of BenchCodedTarget)
class cScopedChdir
{
    public :
        explicit cScopedChdir(const fs::path & aDir) : mOld (fs::current_path()) {fs::current_path(aDir);}
        ~cScopedChdir() {std::error_code anEc; fs::current_path(mOld,anEc);}
        cScopedChdir(const cScopedChdir &) = delete;
        cScopedChdir & operator=(const cScopedChdir &) = delete;
    private :
        fs::path mOld;
};

/// Statistics of a set of tie points compared to the theoretical transformation
struct cStatHomol
{
    size_t mNb      = 0;    ///< number of tie points
    double mPropIn  = 0.0;  ///< proportion with an error below the tolerance
    double mMedErr  = 0.0;  ///< median of the errors
};

class cBenchSIFT
{
    public :
        cBenchSIFT(cParamExeBench & aParam);
        void DoAll();

    private :
        /// Image K is the image 0 transformed by mSim, with a shift of mP0 pixels due to the box of the result
        struct cOneIm
        {
            std::string  mName;
            tSim2dR      mSim;
            cPt2di       mP0;
        };

        /// Pixel of image 0  ->  pixel of image K
        cPt2dr  ToIm(const cOneIm & anIm,const cPt2dr & aP0) const {return anIm.mSim.Value(aP0) - ToR(anIm.mP0);}
        /// Pixel of image J  ->  pixel of image K
        cPt2dr  Transfer(int aJ,int aK,const cPt2dr & aPJ) const
        {
            return ToIm(mVIm.at(aK),mVIm.at(aJ).mSim.Inverse(aPJ+ToR(mVIm.at(aJ).mP0)));
        }

        /// Write the images in aDir (not by a command : the lock of files, used by ToFile, supposes that the current dir is unchanged)
        void GenerateImages(const std::string & aDir);
        /// Run a command of MMVII (in a process), return its status ; if aFailOk, a failure of command is not an error of the bench
        int  RunCom(const cSpecMMVII_Appli &,const std::vector<std::string> & aArgs,const std::vector<std::string> & aOpts={},bool aFailOk=false) const;
        /// Read the tie points of a pair and compare them to the theoretical transformation
        cStatHomol  StatPair(const std::string & aDirTieP,int aJ,int aK) const;
        /// Same, + check of the result : enough points, most of them right
        void  CheckPair(const std::string & aDirTieP,int aJ,int aK,const std::string & aMes) const;
        static std::string NameTieP(const std::string & aDirTieP,const std::string & aIm1,const std::string & aIm2);

        // The cases that were wrong in the past
        void TestUniformImage() const;   ///< the image is written by GenerateImages
        void TestTiles() const;
        /// Points (x,y,sigma,angle) of the SIFT file of image aK in the folder aDirKey
        std::vector<cPt4dr> ReadKeys(const std::string & aDirKey,int aK) const;
        /// Proportion of the points of aVRef that have an equivalent in aVTest
        static double PropFound(const std::vector<cPt4dr> & aVRef,std::vector<cPt4dr> aVTest);
        void TestFilters() const;
        void TestSetVsPair() const;
        void TestReusedIndex() const;
        void TestMulScale() const;
        void TestModeSign() const;
        void TestCmdFiles() const;
        void TestTruncatedKey() const;

        cParamExeBench &    mParam;
        std::vector<cOneIm> mVIm;

        static constexpr int    TheNbIm       = 5;     ///< number of images, image 0 is the reference
        static constexpr double TheTolerance  = 2.0;   ///< tolerance (pixel) on the position of tie points
        static constexpr size_t TheMinNbHomol = 1000;   ///< minimal number of tie points of a pair
        static constexpr double TheMinPropIn  = 0.95;   ///< minimal proportion of tie points verifying the transformation
        static constexpr double TheMinPropTile = 0.99;  ///< minimal proportion of points common with and without tiles
};

cBenchSIFT::cBenchSIFT(cParamExeBench & aParam) :
    mParam (aParam)
{
}

void cBenchSIFT::GenerateImages(const std::string & aDir)
{
    // Image 0 : random size in [800,1200] ^ 2, noise with 2 scales to have features for SIFT
    cPt2di aSz(round_ni(RandInInterval(800,1200)),round_ni(RandInInterval(800,1200)));
    std::vector<cParamNoise> aParamNoise;
    aParamNoise.push_back(cParamNoise{3.0,10.0});
    aParamNoise.push_back(cParamNoise{8.0,10.0});
    cIm2D<tREAL8> aImNoise = CreateImageNoise(aSz,128.0,aParamNoise);
    // 8 bits image, so that images are stored on 8 bits (SIFT reads them as any image)
    cIm2D<tU_INT1> aIm0(aSz);
    for (const auto & aPix : aIm0.DIm())
        aIm0.DIm().SetV(aPix,std::min(255,std::max(0,round_ni(aImNoise.DIm().GetV(aPix)))));

    for (int aK=0 ; aK<TheNbIm ; aK++)
    {
        cOneIm aOneIm;
        aOneIm.mName = "Bench_SIFT_" + ToStr(aK) + ".tif";
        if (aK==0)
        {
            aOneIm.mSim = tSim2dR();   // identity
            aOneIm.mP0  = cPt2di(0,0);
            aIm0.DIm().ToFile(aDir+aOneIm.mName);
        }
        else
        {
            tREAL8 aScale = std::pow(2.0,RandInInterval(-1.0,1.0));   // [0.5,2], uniform in log
            tREAL8 anAngle = RandInInterval(0.0,2*M_PI);
            //  translation qui laisse invariante le centre de l'image (avec un alea de 10 pixel)
            // afin de maximiser l'overlap
            cPt2dr aScRot = cPt2dr(cos(anAngle),sin(anAngle))*aScale;
            cPt2dr aCenter = ToR(aSz) / 2.0;
            cPt2dr aTr = aCenter + cPt2dr::PRandC() * 10.0 - tSim2dR(cPt2dr(0,0),aScRot).Value(aCenter);
            aOneIm.mSim = tSim2dR(aTr,aScRot);

            cTabulatedInterpolator aInterpol(cCubicInterpolator(-0.5),1000,true);
            cInvertMappingFromElem<tSim2dR> aMap(aOneIm.mSim);
            // The result is the image of the box of image 0, its origin is aP0 ; outside, value 128
            auto [aP0,aPtrImK] = aIm0.DIm().AllocReSampleGen(aInterpol,aMap,128.0);
            std::unique_ptr<cDataGenUnTypedIm<2>> aImK(aPtrImK);
            aOneIm.mP0 = aP0;
            aImK->ToFile(aDir+aOneIm.mName);
        }
        mVIm.push_back(aOneIm);
    }

    // Image without any feature, for TestUniformImage
    cIm2D<tU_INT1> aImUnif(cPt2di(300,300),nullptr,eModeInitImage::eMIA_Null);
    aImUnif.DIm().InitCste(100);
    aImUnif.DIm().ToFile(aDir+"Bench_Unif.tif");
}

int cBenchSIFT::RunCom(const cSpecMMVII_Appli & aSpec,const std::vector<std::string> & aArgs,const std::vector<std::string> & aOpts,bool aFailOk) const
{
    cParamCallSys aCom(aSpec,true);
    for (const auto & aArg : aArgs)
        aCom.AddArgs(aArg);
    for (const auto & aOpt : aOpts)   // "Name=Value"
        aCom.AddArgs(aOpt);
    if (aFailOk)
    {
        aCom.AddNoMsg();
        // The failure is expected : hide the error of the command and the "Aborted" of the shell
#if (THE_MACRO_MMVII_SYS==MMVII_SYS_W)
        return std::system((aCom.Com() + " 2>NUL").c_str());
#else
        return std::system(("{ " + aCom.Com() + " ; } 2>/dev/null").c_str());   // group : hides the message of the shell
#endif
    }
    return aCom.ExecuteWithoutMsg(mParam.Show());
}

std::string cBenchSIFT::NameTieP(const std::string & aDirTieP,const std::string & aIm1,const std::string & aIm2)
{
    return cDirsPhProj::StdDirOfType(eTA2007::TieP,aDirTieP) + aIm1 + StringDirSeparator() + aIm2 + ".csv";
}

cStatHomol cBenchSIFT::StatPair(const std::string & aDirTieP,int aJ,int aK) const
{
    // Image names are ordered like the indexes (single digit), so  Im1=J and Im2=K when J<K
    std::string aName = NameTieP(aDirTieP,mVIm.at(aJ).mName,mVIm.at(aK).mName);
    std::ifstream aFile(aName);
    MMVII_INTERNAL_ASSERT_bench(aFile.good(),"Cannot read SIFT tie points " + aName);

    std::vector<double> aVErr;
    std::string aLine;
    std::getline(aFile,aLine);   // header "x1,y1,x2,y2"
    while (std::getline(aFile,aLine))
    {
        double x1,y1,x2,y2;
        if (std::sscanf(aLine.c_str(),"%lf,%lf,%lf,%lf",&x1,&y1,&x2,&y2)==4)
            aVErr.push_back(Norm2(Transfer(aJ,aK,cPt2dr(x1,y1)) - cPt2dr(x2,y2)));
    }

    cStatHomol aRes;
    aRes.mNb = aVErr.size();
    if (aRes.mNb)
    {
        size_t aNbIn = 0;
        for (const auto & anErr : aVErr)
            if (anErr < TheTolerance)
               aNbIn++;
        aRes.mPropIn = double(aNbIn) / aRes.mNb;
        std::nth_element(aVErr.begin(),aVErr.begin()+aVErr.size()/2,aVErr.end());
        aRes.mMedErr = aVErr[aVErr.size()/2];
    }
    return aRes;
}

void cBenchSIFT::CheckPair(const std::string & aDirTieP,int aJ,int aK,const std::string & aMes) const
{
    cStatHomol aStat = StatPair(aDirTieP,aJ,aK);
    if (mParam.Show())
    {
        StdOut() << "  SIFT " << aMes << " " << aJ << "-" << aK
                 << " Nb=" << aStat.mNb << " PropIn=" << aStat.mPropIn << " MedErr=" << aStat.mMedErr << "\n";
    }
    MMVII_INTERNAL_ASSERT_bench(aStat.mNb >= TheMinNbHomol,"Not enough SIFT tie points, " + aMes);
    MMVII_INTERNAL_ASSERT_bench(aStat.mPropIn >= TheMinPropIn,"Too many wrong SIFT tie points, " + aMes);
}

/// Image without any feature : used to give a division by 0
void cBenchSIFT::TestUniformImage() const
{
    MMVII_INTERNAL_ASSERT_bench(RunCom(TheSpecSIFT,{"Bench_Unif.tif","KeyUnif"})==EXIT_SUCCESS,"SIFT on uniform image");
    std::ifstream aKey(cDirsPhProj::StdDirOfType(eTA2007::SiftKey,"KeyUnif") + "SIFT-Bench_Unif.tif.key",std::ios::binary);
    MMVII_INTERNAL_ASSERT_bench(aKey.good(),"No SIFT file for uniform image");
    unsigned int aNbPts = 1;
    aKey.read(reinterpret_cast<char*>(&aNbPts),sizeof(aNbPts));
    MMVII_INTERNAL_ASSERT_bench(aNbPts==0,"SIFT points on uniform image");
}

std::vector<cPt4dr> cBenchSIFT::ReadKeys(const std::string & aDirKey,int aK) const
{
    std::string aName = cDirsPhProj::StdDirOfType(eTA2007::SiftKey,aDirKey) + "SIFT-" + mVIm.at(aK).mName + ".key";
    std::ifstream aFile(aName,std::ios::binary);
    unsigned int aNb=0,aDim=0;
    aFile.read(reinterpret_cast<char*>(&aNb),sizeof(aNb));
    aFile.read(reinterpret_cast<char*>(&aDim),sizeof(aDim));
    MMVII_INTERNAL_ASSERT_bench(aFile.good(),"Cannot read SIFT file " + aName);

    std::vector<cPt4dr> aRes;
    for (unsigned int aKPt=0 ; aKPt<aNb ; aKPt++)
    {
        float aV[4];   // x, y, sigma (with the sign of extremum), angle
        aFile.read(reinterpret_cast<char*>(aV),sizeof(aV));
        aFile.seekg(aDim,std::ios::cur);
        aRes.push_back(cPt4dr(aV[0],aV[1],std::abs(aV[2]),aV[3]));
    }
    MMVII_INTERNAL_ASSERT_bench(aFile.good(),"Truncated SIFT file " + aName);
    return aRes;
}

double cBenchSIFT::PropFound(const std::vector<cPt4dr> & aVRef,std::vector<cPt4dr> aVTest)
{
    auto aCmpX = [](const cPt4dr & aP1,const cPt4dr & aP2) {return aP1.x() < aP2.x();};
    std::sort(aVTest.begin(),aVTest.end(),aCmpX);
    int aNbFound = 0;
    for (const auto & aP : aVRef)
    {
        auto anIt = std::lower_bound(aVTest.begin(),aVTest.end(),cPt4dr(aP.x()-0.5,0,0,0),aCmpX);
        for ( ; (anIt!=aVTest.end()) && (anIt->x() < aP.x()+0.5) ; ++anIt)
        {
            if (     (std::abs(anIt->y()-aP.y()) < 0.5)
                 &&  (std::abs(anIt->z()/aP.z()-1.0) < 0.1)
                 &&  (std::abs(std::remainder(anIt->t()-aP.t(),2*M_PI)) < 0.2)
               )
            {
                aNbFound++;
                break;
            }
        }
    }
    return aNbFound / double(std::max(size_t(1),aVRef.size()));
}

/// Cutting in tiles must not change the result (coordinates of tiles, overlap)
void cBenchSIFT::TestTiles() const
{
    MMVII_INTERNAL_ASSERT_bench(RunCom(TheSpecSIFT,{"Bench_SIFT_[01].tif","KeyOne"},{"Tile=100000"})==EXIT_SUCCESS,"SIFT without tiles");
    MMVII_INTERNAL_ASSERT_bench(RunCom(TheSpecSIFT,{"Bench_SIFT_[01].tif","KeyTile"},{"Tile=400"})==EXIT_SUCCESS,"SIFT with tiles");
    MMVII_INTERNAL_ASSERT_bench(RunCom(TheSpecMatchSIFT,{mVIm.at(0).mName,mVIm.at(1).mName,"KeyTile","TPTile"})==EXIT_SUCCESS,"MatchSIFT with tiles");
    CheckPair("TPTile",0,1,"tiles");

    // Same points with and without tiles
    for (int aK : {0,1})
    {
        std::vector<cPt4dr> aVOne  = ReadKeys("KeyOne",aK);
        std::vector<cPt4dr> aVTile = ReadKeys("KeyTile",aK);
        double aPropKept  = PropFound(aVOne,aVTile);
        double aPropRight = PropFound(aVTile,aVOne);
        if (mParam.Show())
           StdOut() << "  SIFT tiles, image " << aK << " PropKept=" << aPropKept << " PropRight=" << aPropRight << "\n";
        MMVII_INTERNAL_ASSERT_bench(aPropKept  >= TheMinPropTile,"SIFT points lost with tiles");
        MMVII_INTERNAL_ASSERT_bench(aPropRight >= TheMinPropTile,"SIFT points added with tiles");
    }
}

/// Filters of MatchSIFT : keep right points
void cBenchSIFT::TestFilters() const
{
    MMVII_INTERNAL_ASSERT_bench
    (
        RunCom(TheSpecMatchSIFT,{mVIm.at(0).mName,mVIm.at(1).mName,"Key","TPFilt"},{"NeighFilter=1","UniqueFilter=1"})==EXIT_SUCCESS,
        "MatchSIFT with filters"
    );
    CheckPair("TPFilt",0,1,"filters");
}

/// MatchSIFTSet calls MatchSIFTOneIm : same result as MatchSIFT
void cBenchSIFT::TestSetVsPair() const
{
    MMVII_INTERNAL_ASSERT_bench(RunCom(TheSpecMatchSIFT,{mVIm.at(0).mName,mVIm.at(1).mName,"Key","TPPair"})==EXIT_SUCCESS,"MatchSIFT");
    MMVII_INTERNAL_ASSERT_bench(StatPair("TPPair",0,1).mNb == StatPair("TP",0,1).mNb,"MatchSIFT / MatchSIFTSet differ");
}

/// The kd-trees of image 1 are reused from one pair to the next : the files must be those of MatchSIFT, pair by pair
void cBenchSIFT::TestReusedIndex() const
{
    auto aContent = [](const std::string & aName)
    {
        std::ifstream aFile(aName);
        MMVII_INTERNAL_ASSERT_bench(aFile.good(),"Cannot read SIFT tie points " + aName);
        std::ostringstream aRes;
        aRes << aFile.rdbuf();
        return aRes.str();
    };

    const std::vector<std::string> aVOpt {"","MulScale=[4,10,2,20]","TileSize=400"};
    for (size_t aKOpt=0 ; aKOpt<aVOpt.size() ; aKOpt++)
    {
        std::vector<std::string> aOpts;
        if (! aVOpt[aKOpt].empty())
           aOpts.push_back(aVOpt[aKOpt]);
        const std::string aDirSet  = "TPSameSet"  + ToStr(aKOpt);
        const std::string aDirPair = "TPSamePair" + ToStr(aKOpt);

        std::vector<std::string> aOptsSet = aOpts;
        aOptsSet.push_back("AllPair=1");
        MMVII_INTERNAL_ASSERT_bench(RunCom(TheSpecMatchSIFTSet,{"Key",aDirSet},aOptsSet)==EXIT_SUCCESS,"MatchSIFTSet " + aVOpt[aKOpt]);

        // 2 pairs sharing the first image (the second one uses the already built trees) + the last pair
        for (const auto & [aJ,aK] : std::vector<std::pair<int,int>>{{0,1},{0,4},{3,4}})
        {
            const std::string & aIm1 = mVIm.at(aJ).mName;
            const std::string & aIm2 = mVIm.at(aK).mName;
            MMVII_INTERNAL_ASSERT_bench(RunCom(TheSpecMatchSIFT,{aIm1,aIm2,"Key",aDirPair},aOpts)==EXIT_SUCCESS,"MatchSIFT " + aVOpt[aKOpt]);
            MMVII_INTERNAL_ASSERT_bench
            (
                aContent(NameTieP(aDirSet,aIm1,aIm2)) == aContent(NameTieP(aDirPair,aIm1,aIm2)),
                "MatchSIFT / MatchSIFTSet differ " + aVOpt[aKOpt]
            );
        }
    }
}

/// Option MulScale : multi-scale rejection of pairs; selection on sigma and incompatible options
void cBenchSIFT::TestMulScale() const
{
    auto aMatch = [this](const std::string & aDirTieP,const std::string & aMulScale)
    {
        MMVII_INTERNAL_ASSERT_bench
        (
            RunCom(TheSpecMatchSIFT,{mVIm.at(0).mName,mVIm.at(1).mName,"Key",aDirTieP},{"MulScale="+aMulScale})==EXIT_SUCCESS,
            "MatchSIFT with MulScale=" + aMulScale
        );
        return StatPair(aDirTieP,0,1);
    };
    size_t aNbRef = StatPair("TPPair",0,1).mNb;   // written by TestSetVsPair

    // Easy thresholds : same result as without MulScale
    MMVII_INTERNAL_ASSERT_bench(aMatch("TPMulOk","[4,10,2,20]").mNb == aNbRef,"MulScale changes the result");
    // Unreachable threshold : empty result
    MMVII_INTERNAL_ASSERT_bench(aMatch("TPMulRej","[4,10,2,1000000000]").mNb == 0,"MulScale does not reject the pair");
    // SigmaMin : less points, still right
    MMVII_INTERNAL_ASSERT_bench
    (
        RunCom(TheSpecMatchSIFT,{mVIm.at(0).mName,mVIm.at(1).mName,"Key","TPSigMin"},{"SigmaMin=2"})==EXIT_SUCCESS,
        "MatchSIFT with SigmaMin"
    );
    cStatHomol aStat = StatPair("TPSigMin",0,1);
    MMVII_INTERNAL_ASSERT_bench((aStat.mNb>0) && (aStat.mNb<aNbRef),"SigmaMin, selection of points");
    MMVII_INTERNAL_ASSERT_bench(aStat.mPropIn >= TheMinPropIn,"Too many wrong SIFT tie points, SigmaMin");

    // OctaveMax=-2 is a real limit (sigma<0.8), not a "no limit" value
    MMVII_INTERNAL_ASSERT_bench
    (
        RunCom(TheSpecMatchSIFT,{mVIm.at(0).mName,mVIm.at(1).mName,"Key","TPOctMax"},{"OctaveMax=-2"})==EXIT_SUCCESS,
        "MatchSIFT with OctaveMax"
    );
    MMVII_INTERNAL_ASSERT_bench(StatPair("TPOctMax",0,1).mNb < aNbRef,"OctaveMax=-2 is ignored");

    // MatchSIFT must fail here, RunCom hides the expected error messages
    const std::vector<std::vector<std::string>> aVBadOpts
    {
        {"MulScale=[4,10,2]"},
        {"SigmaMin=2","OctaveMin=0"},
        {"SigmaMax=20","OctaveMax=3"}
    };
    for (const auto & aBadOpts : aVBadOpts)
    {
        MMVII_INTERNAL_ASSERT_bench
        (
            RunCom(TheSpecMatchSIFT,{mVIm.at(0).mName,mVIm.at(1).mName,"Key","TPBadOpt"},aBadOpts,true)!=EXIT_SUCCESS,
            "MatchSIFT accepts " + aBadOpts.front() + " ..."
        );
    }

    // The option is transmitted by MatchSIFTSet
    MMVII_INTERNAL_ASSERT_bench
    (
        RunCom(TheSpecMatchSIFTSet,{"Key","TPMulSet"},{"AllPair=1","MulScale=[4,1000000000]"})==EXIT_SUCCESS,
        "MatchSIFTSet with MulScale"
    );
    MMVII_INTERNAL_ASSERT_bench(StatPair("TPMulSet",0,1).mNb == 0,"MulScale not transmitted by MatchSIFTSet");
}

/// Option ModeSign : right points, of the expected sign
void cBenchSIFT::TestModeSign() const
{
    // Points of image aK : (x,y,sigma), sigma being negative for a minimum
    auto aReadSigned = [this](int aK)
    {
        std::string aName = cDirsPhProj::StdDirOfType(eTA2007::SiftKey,"Key") + "SIFT-" + mVIm.at(aK).mName + ".key";
        std::ifstream aFile(aName,std::ios::binary);
        unsigned int aNb=0,aDim=0;
        aFile.read(reinterpret_cast<char*>(&aNb),sizeof(aNb));
        aFile.read(reinterpret_cast<char*>(&aDim),sizeof(aDim));
        std::vector<cPt3dr> aRes;
        for (unsigned int aKPt=0 ; aKPt<aNb ; aKPt++)
        {
            float aV[4];   // x, y, sigma, angle
            aFile.read(reinterpret_cast<char*>(aV),sizeof(aV));
            aFile.seekg(aDim,std::ios::cur);
            aRes.push_back(cPt3dr(aV[0],aV[1],aV[2]));
        }
        MMVII_INTERNAL_ASSERT_bench(aFile.good(),"Cannot read SIFT file " + aName);
        return aRes;
    };
    const std::vector<cPt3dr> aVKp0 = aReadSigned(0);
    const std::vector<cPt3dr> aVKp1 = aReadSigned(1);

    // Is there a point of the sign at this position (the positions of tie points are written with 3 digits)
    auto aHasSign = [](const std::vector<cPt3dr> & aVKp,double aX,double aY,bool isMax)
    {
        return std::any_of(aVKp.begin(),aVKp.end(),[&](const cPt3dr & aP)
               {return (std::abs(aP.x()-aX)<0.002) && (std::abs(aP.y()-aY)<0.002) && ((aP.z()>=0)==isMax);});
    };

    for (const std::string aMode : {"Mixed","Splited","OnlyMax","OnlyMin"})
    {
        const std::string aDirTieP = "TPSign" + aMode;
        MMVII_INTERNAL_ASSERT_bench
        (
            RunCom(TheSpecMatchSIFTSet,{"Key",aDirTieP},{"AllPair=1","ModeSign="+aMode})==EXIT_SUCCESS,
            "MatchSIFTSet with ModeSign=" + aMode
        );
        CheckPair(aDirTieP,0,1,aMode);

        std::ifstream aFile(NameTieP(aDirTieP,mVIm.at(0).mName,mVIm.at(1).mName));
        std::string aLine;
        std::getline(aFile,aLine);   // header
        while (std::getline(aFile,aLine))
        {
            double x1,y1,x2,y2;
            if (std::sscanf(aLine.c_str(),"%lf,%lf,%lf,%lf",&x1,&y1,&x2,&y2)!=4)
               continue;
            bool aOkMax = aHasSign(aVKp0,x1,y1,true)  && aHasSign(aVKp1,x2,y2,true);
            bool aOkMin = aHasSign(aVKp0,x1,y1,false) && aHasSign(aVKp1,x2,y2,false);
            bool aOk = (aMode=="Mixed") || ((aMode=="OnlyMax") ? aOkMax : ((aMode=="OnlyMin") ? aOkMin : (aOkMax||aOkMin)));
            MMVII_INTERNAL_ASSERT_bench(aOk,"Wrong sign of SIFT tie point, ModeSign=" + aMode);
        }
    }
}

/// A truncated SIFT file must be refused
/// One file per image memorizes the command of TieP-SIFTPCar and the number of points
void cBenchSIFT::TestCmdFiles() const
{
    const std::string aDirKey = cDirsPhProj::StdDirOfType(eTA2007::SiftKey,"Key");
    for (const auto & anIm : mVIm)
    {
        const std::string aNameCmd = aDirKey + "Cmd-" + anIm.mName + "." + GlobTaggedNameDefSerial();
        MMVII_INTERNAL_ASSERT_bench(ExistFile(aNameCmd),"No command file " + aNameCmd);

        // Read with a structure having the same tags as the one of TieP-SIFTPCar
        cSiftCmdBench aInfo;
        ReadFromFile(aInfo,aNameCmd);

        std::ifstream aFile(aDirKey + "SIFT-" + anIm.mName + ".key",std::ios::binary);
        unsigned int aNb=0;
        aFile.read(reinterpret_cast<char*>(&aNb),sizeof(aNb));
        MMVII_INTERNAL_ASSERT_bench(aFile.good(),"Cannot read SIFT file of " + anIm.mName);

        MMVII_INTERNAL_ASSERT_bench(aInfo.mCommand.find("TieP-SIFTPCar") != std::string::npos,"Command file : no command name");
        MMVII_INTERNAL_ASSERT_bench(aInfo.mCommand.find(anIm.mName) != std::string::npos,"Command file : no image name");
        MMVII_INTERNAL_ASSERT_bench(aInfo.mCommand.find(GIP_LevCall + "=") == std::string::npos,"Command file : internal args");
        MMVII_INTERNAL_ASSERT_bench(aInfo.mCommand.find(GIP_PatternGMA) == std::string::npos,"Command file : internal args");
        MMVII_INTERNAL_ASSERT_bench(aInfo.mTime >= 0,"Command file : bad time");
        MMVII_INTERNAL_ASSERT_bench(aInfo.mNbPts == static_cast<int>(aNb),"Command file : bad number of points");
    }

    // The options of the user are kept (folder written by TestTiles)
    cSiftCmdBench aInfo;
    ReadFromFile(aInfo,cDirsPhProj::StdDirOfType(eTA2007::SiftKey,"KeyTile") + "Cmd-" + mVIm.at(0).mName + "." + GlobTaggedNameDefSerial());
    MMVII_INTERNAL_ASSERT_bench(aInfo.mCommand.find("Tile=400") != std::string::npos,"Command file : option lost");
}

void cBenchSIFT::TestTruncatedKey() const
{
    std::string aDirKey  = cDirsPhProj::StdDirOfType(eTA2007::SiftKey,"Key");
    std::string aDirBad  = cDirsPhProj::StdDirOfType(eTA2007::SiftKey,"KeyBad");
    CreateDirectories(aDirBad);
    for (int aK : {0,1})
    {
        std::string aNameKey = "SIFT-" + mVIm.at(aK).mName + ".key";
        fs::copy_file(aDirKey+aNameKey,aDirBad+aNameKey,fs::copy_options::overwrite_existing);
    }
    std::string aNameBad = aDirBad + "SIFT-" + mVIm.at(1).mName + ".key";
    fs::resize_file(aNameBad,fs::file_size(aNameBad)/2);

    // MatchSIFT must fail here, RunCom hides the expected error messages
    MMVII_INTERNAL_ASSERT_bench
    (
        RunCom(TheSpecMatchSIFT,{mVIm.at(0).mName,mVIm.at(1).mName,"KeyBad","TPBad"},{},true)!=EXIT_SUCCESS,
        "MatchSIFT accepts a truncated SIFT file"
    );
}

void cBenchSIFT::DoAll()
{
    std::string aDir = cMMVII_Appli::TmpDirTestMMVII() + "SIFT" + StringDirSeparator();
    CreateDirectories(aDir);
    GenerateImages(aDir);   // before the change of directory
    cScopedChdir aScopeChD(aDir);

    // Main test : all the pairs of images
    MMVII_INTERNAL_ASSERT_bench(RunCom(TheSpecSIFT,{"Bench_SIFT_.*tif","Key"})==EXIT_SUCCESS,"SIFT");
    MMVII_INTERNAL_ASSERT_bench(RunCom(TheSpecMatchSIFTSet,{"Key","TP"},{"AllPair=1"})==EXIT_SUCCESS,"MatchSIFTSet");
    for (int aJ=0 ; aJ<TheNbIm ; aJ++)
        for (int aK=aJ+1 ; aK<TheNbIm ; aK++)
            CheckPair("TP",aJ,aK,"all pairs");

    TestUniformImage();
    TestTiles();
    TestFilters();
    TestSetVsPair();
    TestReusedIndex();
    TestMulScale();
    TestModeSign();
    TestCmdFiles();
    TestTruncatedKey();
}

}; // anonymous namespace

void BenchSIFT(cParamExeBench & aParam)
{
    if (! aParam.NewBench("SIFT"))
        return;

    cBenchSIFT aBench(aParam);
    aBench.DoAll();

    aParam.EndBench();
}

}; // MMVII
