#include "MMVII_TLS.h"

#include <functional>
#include <fstream>

#include "../Mesh/happly.h"
#include "E57SimpleReader.h"
#include "MMVII_TplGradImFilter.h"
#include "MMVII_Tpl_Images.h"
#include "MMVII_ImageInfoExtract.h"
#include "../SymbDerGen/Formulas_CentralProj.h"
#include "MMVII_Interpolators.h"
#include "MMVII_util.h"
#include "MMVII_QuadTree.h"


namespace MMVII
{
template <class Type>
cPtxd<Type,3> cart2spher(const cPtxd<Type,3> & aPtCart)
{
    tREAL8 dist = Norm2(aPtCart);
    tREAL8 theta =  atan2(aPtCart.y(),aPtCart.x());
    tREAL8 distxy = Norm2(Proj(aPtCart));
    tREAL8 phi =  atan2(aPtCart.z(),distxy);
    return {theta, phi, dist};
}

template <class Type>
cPtxd<Type,3> spher2cart(const cPtxd<Type,3> & aPtspher)
{
    tREAL8 dhz = aPtspher.z()*cos(aPtspher.y());
    tREAL8 x = dhz* cos(aPtspher.x());
    tREAL8 y = dhz* sin(aPtspher.x());
    tREAL8 z = aPtspher.z()*sin(aPtspher.y());
    return {x, y, z};
}

template cPt3df cart2spher(const cPt3df & aPtspher);
template cPt3dr cart2spher(const cPt3dr & aPtspher);
template cPt3df spher2cart(const cPt3df & aPtspher);
template cPt3dr spher2cart(const cPt3dr & aPtspher);

tREAL8 toMinusPiPlusPi(tREAL8 aAng, tREAL8 aOffset)
{
    if (!std::isfinite(aAng))
        return aAng;
    while (aAng-aOffset<-M_PI)  aAng += 2*M_PI;
    while (aAng-aOffset>M_PI)  aAng -= 2*M_PI;
    return aAng;
}


template <typename T>
cLazyRaster<T>::cLazyRaster(std::string & p) : mPath(p) {}

template <typename T>
bool cLazyRaster<T>::isReady() { return mRaster.get();}

template <typename T>
void cLazyRaster<T>::Fill(cPt2di size, T(*func)(int, const void*), const void* context,
          const std::vector<int>& vectCol, const std::vector<int>& vectLine, size_t totalPts) {
    std::unique_lock<std::shared_mutex> lock(mMutex);

    mRaster = std::make_unique<cIm2D<T>>(size, nullptr, eModeInitImage::eMIA_Null);
    auto& aRasterData = mRaster->DIm();

    for (size_t i = 0; i < totalPts; ++i) {
        cPt2di aPcl = {vectCol[i], vectLine[i]};
        aRasterData.SetV(aPcl, func(i, context));
    }
}

template <typename T>
cIm2D<T>& cLazyRaster<T>::GetRawImage() const {
    std::shared_lock<std::shared_mutex> lock(mMutex);
    MMVII_INTERNAL_ASSERT_tiny(mRaster != nullptr, "Raster not ready!");
    return *mRaster;
}

template <typename T>
void cLazyRaster<T>::Forget()
{
    mRaster.reset(nullptr);
}

// explicit instanciation
template class cLazyRaster<tREAL4>;
template class cLazyRaster<tU_INT1>;

//------------------------------------------------------------------------------


cTLSImporter::cTLSImporter() :
    mHasRowCol(false), mNoMiss(false), mAllPointsReturn(false), mIsStructured(false),
    mReadPose(), mDistMinToExist(1e-5),
    mNbCol            (0),
    mNbLine           (0),
    mThetaStart        (NAN),
    mThetaStep         (NAN),
    mPhiStart          (NAN),
    mPhiStep           (NAN),
    mVertRot           (cRotation3D<tREAL8>::Identity()),
    mRotInput2Raster   (cRotation3D<tREAL8>::RotFromCanonicalAxes("k-i-j"))
{

}

using  namespace happly;

void cTLSImporter::readPlyPoints(std::string aPlyFileName, bool aForceGreenAsIntensity)
{
    StdOut() << "Read ply file " << aPlyFileName << "..." << std::endl;
    mVectPtsXYZ.clear();
    mVectPtsTPD.clear();
    mVectPtsIntens.clear();
    mVectPtsCol.clear();
    mVectPtsLine.clear();
    try
    {
        PLYData  aPlyF(aPlyFileName,false);
        auto aElementsNames = aPlyF.getElementNames();
        // Read points
        {
            std::vector<std::array<double, 3>> aVecPts = aPlyF.getVertexPositions();
            mVectPtsXYZ.resize(aVecPts.size());
            for (size_t i=0; i<aVecPts.size(); ++i)
            {
                mVectPtsXYZ[i] = cPt3df(aVecPts[i][0],aVecPts[i][1],aVecPts[i][2]);
            }
        }

        mHasCartesian = true;
        mHasIntensity = false;
        mHasSpherical = false;
        mHasRowCol = false;

        // try to fill points attribute with any "i", "I" or "*intens*" property
        auto aVertProps = aPlyF.getElement("vertex").getPropertyNames();
        auto aPropIntensityName = std::find_if(aVertProps.begin(), aVertProps.end(), [](const std::string &s){
            return (ToLower(s)=="i") || (ToLower(s).find("intens") != std::string::npos);
        });
        auto aPropGreenName = std::find_if(aVertProps.begin(), aVertProps.end(), [](const std::string &s){
            return (ToLower(s)=="g") || (ToLower(s).find("green") != std::string::npos);
        });
        if (aForceGreenAsIntensity || (aPropIntensityName == aVertProps.end()))
        {
            if (aPropGreenName!= aVertProps.end())
            {
                mHasIntensity = true;
                std::vector<tU_INT1> aVectPtsIntensUint8 = aPlyF.getElement("vertex").getProperty<tU_INT1>(*aPropGreenName);
                mVectPtsIntens.resize(aVectPtsIntensUint8.size());
                StdOut() << "Use green as intensity\n";
                for (size_t i=0; i<mVectPtsIntens.size(); ++i)
                {
                    mVectPtsIntens[i] = aVectPtsIntensUint8[i]/255.;
                }
            }
        } else {
            if (aPropIntensityName != aVertProps.end())
            {
                mHasIntensity = true;
                mVectPtsIntens = aPlyF.getElement("vertex").getProperty<tREAL4>(*aPropIntensityName);
            }
        }

    }
    catch (const std::runtime_error &e)
    {
        MMVII_UserError(eTyUEr::eReadFile, std::string("Error reading PLY file \"") + aPlyFileName + "\": " + e.what());
    }
}

int cTLSImporter::getNumberScansInE57(std::string aE57FileName) const
{
    StdOut() << "Get Data3DCount from e57 file " << aE57FileName << "..." << std::endl;
    try
    {
        e57::Reader reader( aE57FileName, {});
        MMVII_INTERNAL_ASSERT_tiny(reader.IsOpen(), "Error: unable to open file " + aE57FileName)
        StdOut() << "Data3DCount: " << reader.GetData3DCount() << "\n";
        return reader.GetData3DCount();
    }
    catch (const std::runtime_error &e)
    {
        MMVII_UserError(eTyUEr::eReadFile, std::string("Error reading E57 file \"") + aE57FileName + "\": " + e.what());
    }
    catch (...)
    {
        MMVII_UserError(eTyUEr::eReadFile, std::string("Error reading E57 file \"") + aE57FileName + "\"");
    }
    return 0;
}

void cTLSImporter::readE57Points(std::string aE57FileName, int aScanNumber, bool aForceGreenAsIntensity)
{
    StdOut() << "Read e57 file " << aE57FileName << " scan " << aScanNumber << "..." << std::endl;
    mVectPtsXYZ.clear();
    mVectPtsTPD.clear();
    mVectPtsIntens.clear();
    mVectPtsCol.clear();
    mVectPtsLine.clear();
    try
    {
        e57::Reader reader( aE57FileName, {});
        MMVII_INTERNAL_ASSERT_tiny(reader.IsOpen(), "Error: unable to open file " + aE57FileName)
        //StdOut() << "Image2DCount: " << reader.GetImage2DCount() << "\n";
        //StdOut() << "Data3DCount: " << reader.GetData3DCount() << "\n";
        MMVII_INTERNAL_ASSERT_tiny(aScanNumber<reader.GetData3DCount(),
                                   "Error: Ask for scan " + std::to_string(aScanNumber)+
                                   " but file has only " + std::to_string(reader.GetData3DCount())+ " scans.")
        e57::E57Root fileHeader;
        reader.GetE57Root( fileHeader );
        /*StdOut() << fileHeader.formatName << " =? " << "ASTM E57 3D Imaging Data File" << std::endl;
        StdOut() << fileHeader.versionMajor << " =? " << 1 << std::endl;
        StdOut() << fileHeader.versionMinor << " =? " << 0 << std::endl;
        StdOut() << fileHeader.guid << " =? " << "Zero Points GUID" << std::endl;*/
        e57::Data3D data3DHeader;
        reader.ReadData3D(aScanNumber, data3DHeader );
        // data3DHeader.indexBounds is not correct
        const uint64_t cNumPoints = data3DHeader.pointCount;
        e57::Data3DPointsFloat pointsData( data3DHeader );
        auto vectorReader = reader.SetUpData3DPointsData(aScanNumber, cNumPoints, pointsData );
        const uint64_t cNumRead = vectorReader.read();
        MMVII_INTERNAL_ASSERT_tiny(cNumPoints==cNumRead, "Error: cNumPoints!=cNumRead")

        mHasCartesian = pointsData.cartesianX && pointsData.cartesianY && pointsData.cartesianZ;
        if (!pointsData.intensity)
            aForceGreenAsIntensity = true; // at least try green
        mHasIntensity = aForceGreenAsIntensity ? (pointsData.colorGreen!=nullptr) : (pointsData.intensity!=nullptr);
        mHasSpherical = pointsData.sphericalAzimuth && pointsData.sphericalElevation && pointsData.sphericalRange;
        mHasRowCol = pointsData.columnIndex && pointsData.rowIndex;

        if (mHasCartesian){
            mVectPtsXYZ.resize(cNumRead);
            for (uint64_t i=0;i<cNumRead;++i)
                mVectPtsXYZ[i] = {pointsData.cartesianX[i], pointsData.cartesianY[i], pointsData.cartesianZ[i]};
        }
        if (mHasSpherical){
            mVectPtsTPD.resize(cNumRead);
            for (uint64_t i=0;i<cNumRead;++i)
                mVectPtsTPD[i] = {pointsData.sphericalAzimuth[i], pointsData.sphericalElevation[i], pointsData.sphericalRange[i]};
        }
        if (mHasIntensity){
            mVectPtsIntens.resize(cNumRead);
            if (aForceGreenAsIntensity)
            {
                for (uint64_t i=0;i<cNumRead;++i)
                    mVectPtsIntens[i] = pointsData.colorGreen[i]/255.;
            } else {
                for (uint64_t i=0;i<cNumRead;++i)
                    mVectPtsIntens[i] = pointsData.intensity[i];
            }
        }
        if (mHasRowCol){
            mVectPtsLine.resize(cNumRead);
            mVectPtsCol.resize(cNumRead);
            mNbLine = 0;
            for (uint64_t i=0;i<cNumRead;++i)
            {
                mVectPtsLine[i] = pointsData.rowIndex[i];
                if (pointsData.rowIndex[i] >= mNbLine)
                    mNbLine = pointsData.rowIndex[i] + 1;
            }
            mNbCol = 0;
            for (uint64_t i=0;i<cNumRead;++i)
            {
                mVectPtsCol[i] = pointsData.columnIndex[i];
                if (pointsData.columnIndex[i] >= mNbCol)
                    mNbCol = pointsData.columnIndex[i] + 1;
            }
        }

        vectorReader.close();
        cRotation3D<tREAL8> aRotTLS2MM = cRotation3D<tREAL8>::RotFromCanonicalAxes("k-i-j");
        cRotation3D<tREAL8> aRot = cRotation3D(Quat2MatrRot<tREAL8>({data3DHeader.pose.rotation.w,data3DHeader.pose.rotation.x,
                                                 data3DHeader.pose.rotation.y,data3DHeader.pose.rotation.z}).Transpose(), false);

        auto aPreviousPose = mReadPose;

        mReadPose.emplace(cPt3dr(data3DHeader.pose.translation.x,data3DHeader.pose.translation.y,data3DHeader.pose.translation.z),
                          (aRotTLS2MM*aRot).MapInverse());

        if ((mLastFileRead==aE57FileName) && aPreviousPose)
            MMVII_INTERNAL_ASSERT_always(
                (aPreviousPose->Tr()-mReadPose->Tr()==cPt3dr(0.,0.,0.))
                    &&(aPreviousPose->Rot().ToWPK()-mReadPose->Rot().ToWPK()==cPt3dr(0.,0.,0.)),
                "Error: different poses for scans in this file!");
    }
    catch (const std::runtime_error &e)
    {
        MMVII_UserError(eTyUEr::eReadFile, std::string("Error reading E57 file \"") + aE57FileName + "\": " + e.what());
    }
    catch (...)
    {
        MMVII_UserError(eTyUEr::eReadFile, std::string("Error reading E57 file \"") + aE57FileName + "\"");
    }
}


void cTLSImporter::readPtxPoints(std::string aPtxFileName, bool aForceGreenAsIntensity)
{
    StdOut() << "Read PTX file " << aPtxFileName << "..." << std::endl;
    mVectPtsXYZ.clear();
    mVectPtsTPD.clear();
    mVectPtsIntens.clear();
    mVectPtsCol.clear();
    mVectPtsLine.clear();
    try
    {
        std::ifstream  aPtxFile(aPtxFileName);
        if(!aPtxFile.is_open())
            throw std::runtime_error("Unable to open file "+aPtxFileName);
        mHasCartesian = true;
        mHasIntensity = true; // to check
        mHasSpherical = false;
        mHasRowCol = true; // directly computed
        mIsStructured = true;
        mNoMiss = false;
        mAllPointsReturn = false;

        aPtxFile >> mNbCol;
        aPtxFile >> mNbLine;
        tREAL8 aTx, aTy, aTz;
        aPtxFile >> aTx >> aTy >> aTz;
        tREAL8 aR11, aR12, aR13;
        aPtxFile >> aR11 >> aR12 >> aR13;
        tREAL8 aR21, aR22, aR23;
        aPtxFile >> aR21 >> aR22 >> aR23;
        tREAL8 aR31, aR32, aR33;
        aPtxFile >> aR31 >> aR32 >> aR33;
        mReadPose.emplace(cPt3dr(aTx, aTy, aTz),
                          cRotation3D<tREAL8>({aR11, aR12, aR13}, {aR21, aR22, aR23}, {aR31, aR32, aR33}, false));
        char tmp[200];
        aPtxFile.getline(tmp, 200); // for now just skip transformation matrix
        aPtxFile.getline(tmp, 200);
        aPtxFile.getline(tmp, 200);
        aPtxFile.getline(tmp, 200);

        mVectPtsXYZ.resize(mNbCol*mNbLine);
        mVectPtsCol.resize(mNbCol*mNbLine);
        mVectPtsLine.resize(mNbCol*mNbLine);

        long i =0 ;
        tREAL8 aX, aY, aZ, aI;
        // for 1st line we test if there is intensity
        aPtxFile.getline(tmp, 200);
        std::istringstream iss(tmp);
        iss >> aX >> aY >> aZ >> aI;
        mVectPtsXYZ[i] = {aX, aY, aZ};
        if (iss.bad())
        {
            mHasIntensity = false;
        } else {
            mVectPtsIntens.resize(mNbCol*mNbLine);
            mVectPtsIntens[i] = aI;
        }

        for (long aCol = 0; aCol < mNbCol; aCol++)
        {
            for (long aRow = 0; aRow < mNbLine; aRow++)
            {
                ++i;
                aPtxFile.getline(tmp, 200);
                std::istringstream iss(tmp);
                iss >> aX >> aY >> aZ;
                mVectPtsXYZ[i] = {aX, aY, aZ};
                mVectPtsCol[i] = aCol;
                mVectPtsLine[i] = aRow;
                if (mHasIntensity)
                {
                    iss >> aI;
                    mVectPtsIntens[i] = aI;
                }
            }
        }
    }
    catch (const std::runtime_error &e)
    {
        MMVII_UserError(eTyUEr::eReadFile, std::string("Error reading PTX file \"") + aPtxFileName + "\": " + e.what());
    }
}

bool cTLSImporter::read(const std::string & aName, int aScanNum, bool OkNone,
                        bool aForceStructured, std::string aStrInput2TLS, bool aForceGreenAsIntensity)
{
    std::string aPost = LastPostfix(aName);
    if (UCaseEqual(aPost,"ply"))
       readPlyPoints(aName, aForceGreenAsIntensity);
    else if (UCaseEqual(aPost,"e57"))
       readE57Points(aName, aScanNum, aForceGreenAsIntensity);
    else if (UCaseEqual(aPost,"ptx"))
        readPtxPoints(aName, aForceGreenAsIntensity);
    else
    {
        if (! OkNone)
        {
           MMVII_UnclassifiedUsEr("Cannot read cloud for " + aName);
        }
        return false;
    }
    if (aForceStructured)
        mIsStructured = true;

    StdOut() << "Read data: ";
    if (HasCartesian())
        StdOut() << mVectPtsXYZ.size() << " cartesian points";
    if (HasSpherical())
        StdOut() << mVectPtsTPD.size() << " spherical points";
    if (HasIntensity())
        StdOut() << " with intensity";
    if (HasRowCol())
        StdOut() << " with row-col";
    StdOut() << "\n";

    if (HasCartesian() && !HasSpherical())
    {
        auto aRotInput2TLS = cRotation3D<tREAL8>::RotFromCanonicalAxes(aStrInput2TLS);
        // apply rotframe to original points
        for (auto & aPtXYZ : mVectPtsXYZ)
        {
            aPtXYZ = ToF(aRotInput2TLS.Value(ToR(aPtXYZ)));
        }
        convertToThetaPhiDist();
    } else if (!HasCartesian() && HasSpherical()) // mTransfoIJK not used if spherical
    {
        convertToXYZ();
    }

    mLastFileRead = aName;
    return true;
}



void cTLSImporter::convertToThetaPhiDist()
{
    StdOut() << "convertToThetaPhiDist\n";
    mNoMiss = false;
    mAllPointsReturn = false;
    mVectPtsTPD.resize(mVectPtsXYZ.size()); // all points in theta-phi-dist
    size_t aNbPtsNul = 0;
    for (size_t i=0; i<mVectPtsTPD.size(); ++i)
    {
        mVectPtsTPD[i] = cart2spher(mVectPtsXYZ[i]);
        if (mVectPtsTPD[i].z()<mDistMinToExist)
            aNbPtsNul++;
    }
    StdOut() << aNbPtsNul << " null points\n";
    mNoMiss = mIsStructured || (aNbPtsNul>0);
    mAllPointsReturn = (aNbPtsNul==0);
}


void cTLSImporter::convertToXYZ()
{
    StdOut() << "convertToXYZ\n";
    mNoMiss = false;
    mAllPointsReturn = false;
    mVectPtsXYZ.resize(mVectPtsTPD.size());
    size_t aNbPtsNul = 0;
    for (size_t i=0; i<mVectPtsTPD.size(); ++i)
    {
        mVectPtsXYZ[i] = spher2cart(mVectPtsTPD[i]);
        if (mVectPtsTPD[i].z()<mDistMinToExist)
            aNbPtsNul++;
    }
    StdOut() << aNbPtsNul << " null points\n";
    mNoMiss = mIsStructured || (aNbPtsNul>0);
    mAllPointsReturn = (aNbPtsNul==0);
}

bool cTLSImporter::checkLineCol()
{
    auto [aColMinIt, aColMaxIt] = std::minmax_element(mVectPtsCol.begin(), mVectPtsCol.end());
    auto [aLineMinIt, aLineMaxIt] = std::minmax_element(mVectPtsLine.begin(), mVectPtsLine.end());
    bool isOk = true;
    if ((*aColMinIt<0) || (*aColMaxIt>mNbCol-1))
        isOk = false;
    if ((*aLineMinIt<0) || (*aLineMaxIt>mNbLine-1))
        isOk = false;
    StdOut() << "checkLineCol: " << *aColMinIt << " " << *aColMaxIt
             << " " << *aLineMinIt << " " << *aLineMaxIt
             << " " << mNbCol << " " << mNbLine << "\n";
    MMVII_INTERNAL_ASSERT_tiny(isOk,"Error: checkLineCol");
    mNbCol = *aColMaxIt + 1;
    mNbLine = *aLineMaxIt + 1;
    return isOk;
}


float cTLSImporter::ColToLocalThetaApprox(float aCol) const
{
    return mThetaStart + aCol * mThetaStep;
}

float cTLSImporter::LineToLocalPhiApprox(float aLine) const
{
    return mPhiStart + aLine * mPhiStep;
}

float cTLSImporter::LocalThetaToColApprox(float aTheta) const
{
    tREAL8 aNbCol2pi = 2 * M_PI / fabs(mThetaStep);
    tREAL8 aCol = (aTheta - mThetaStart) / mThetaStep;
    // try to return to [-aNbCol2pi/2 : aNbCol2pi/2]
    if (aCol<-aNbCol2pi/2)
        return aCol+aNbCol2pi;
    if (aCol>aNbCol2pi*3/2)
        return aCol-aNbCol2pi;
    return aCol;
}

float cTLSImporter::LocalPhiToLineApprox(float aPhi) const
{
    return (aPhi - mPhiStart) / mPhiStep;
}

void cTLSImporter::decimXY(const cPt2di & aDecimXY)
{
    if (aDecimXY==cPt2di(1,1))
        return;
    StdOut() << "decimXY\n";
    MMVII_INTERNAL_ASSERT_tiny(HasRowCol(),"Error: ComputeRotInput2Raster needs row/col");

    size_t aNewNbPts = mVectPtsTPD.size() / aDecimXY.x() / aDecimXY.y() + 1; // ???
    std::vector<int> aNewVectPtsLine;
    aNewVectPtsLine.reserve(aNewNbPts);
    std::vector<int> aNewVectPtsCol;
    aNewVectPtsCol.reserve(aNewNbPts);
    std::vector<cPt3df> aNewVectPtsXYZ;
    aNewVectPtsXYZ.reserve(aNewNbPts);
    std::vector<tREAL4> aNewVectPtsIntens;
    aNewVectPtsIntens.reserve(aNewNbPts);
    std::vector<cPt3df> aNewVectPtsTPD;
    aNewVectPtsTPD.reserve(aNewNbPts);
    size_t j = 0;
    cPt2di aDecimMid(aDecimXY.x() / 2,aDecimXY.y() / 2);

    for (size_t i=0; i<mVectPtsTPD.size(); ++i)
    {
        if (((mVectPtsLine[i] % aDecimXY.y()) == aDecimMid.y())
            && ((mVectPtsCol[i] % aDecimXY.x()) == aDecimMid.x()))
        {
            aNewVectPtsLine.push_back(mVectPtsLine[i] / aDecimXY.y());
            aNewVectPtsCol.push_back(mVectPtsCol[i] / aDecimXY.x());
            aNewVectPtsXYZ.push_back(mVectPtsXYZ[i]);
            aNewVectPtsIntens.push_back(mVectPtsIntens[i]);
            aNewVectPtsTPD.push_back(mVectPtsTPD[i]);

            /*if (mVectPtsCol[i]==0)
            {
                std::cout<<i<<" "<<j<<" "<<aNewVectPtsLine[j]<<" "<<mVectPtsLine[i]<<" "<<aDecimXY.y()
                          <<" "<<aNewVectPtsCol[j]<<" "<<mVectPtsCol[i]<<" "<<aDecimXY.x()
                          <<aNewVectPtsXYZ[j]<<" "<<aNewVectPtsTPD[j]<<"\n";
            }*/
            ++j;
        }
    }
    StdOut() << "decim " <<  mVectPtsTPD.size() << " " << aNewNbPts << " " << j << "\n";
    StdOut() << "before " <<  mThetaStep << " " << mPhiStep << " " << "\n";
    StdOut() << "size " <<  mNbCol << " " << mNbLine << " " << "\n";
    //MMVII_INTERNAL_ASSERT_tiny(aNewNbPts==j,"Error in decimation");

    mThetaStep *= aDecimXY.x();
    mPhiStep *= aDecimXY.y();

    mNbCol = (mNbCol + aDecimXY.x() - 1) / aDecimXY.x(); // if original size is 6991, decim 2 => 3495, but last was 6990 => 3495
    mNbLine = (mNbLine + aDecimXY.y() - 1) / aDecimXY.y();

    std::swap(aNewVectPtsLine, mVectPtsLine);
    std::swap(aNewVectPtsCol, mVectPtsCol);
    std::swap(aNewVectPtsXYZ, mVectPtsXYZ);
    std::swap(aNewVectPtsIntens, mVectPtsIntens);
    std::swap(aNewVectPtsTPD, mVectPtsTPD);

    StdOut() << "after " <<  mThetaStep << " " << mPhiStep << " " << "\n";
    StdOut() << "size " <<  mNbCol << " " << mNbLine << " " << "\n";
    StdOut() << "=> " <<  mVectPtsTPD.size() << "\n";
}


void cTLSImporter::ComputeAggregatedAngles()
{
    mVectPhisCol.resize(mNbLine, 0.);
    mVectThetasLine.resize(mNbCol, 0.);
    std::vector<int> aNbMesPhisCol(mNbLine,0);
    std::vector<int> aNbMesThetasLine(mNbCol,0);
    for (size_t i=0; i<mVectPtsTPD.size(); ++i)
    {
        if (mVectPtsTPD[i].z()<mDistMinToExist)
            continue;
        mVectPhisCol.at(mVectPtsLine[i]) += mVectPtsTPD[i].y();
        aNbMesPhisCol.at(mVectPtsLine[i])++;
        mVectThetasLine.at(mVectPtsCol[i]) += mVectPtsTPD[i].x();
        aNbMesThetasLine.at(mVectPtsCol[i])++;
    }
    // compute average (NAN for no data)
    for (int i=0; i<mNbLine; ++i)
    {
        mVectPhisCol[i] /= aNbMesPhisCol[i];
    }
    for (int i=0; i<mNbCol; ++i)
    {
        mVectThetasLine[i] /= aNbMesThetasLine[i];
    }
    // TODO: check that phis are constant among first and last lines

    // export mean thetas per col
    std::fstream file_thetas;
    file_thetas.open("thetas.txt", std::ios_base::out);
    for (auto aTheta:mVectThetasLine)
    {
        file_thetas << aTheta << "\n";
    }
    //file_thetas << "\n";
    file_thetas.close();
}

float cTLSImporter::LocalPhiToLinePrecise(float aPhi) const
{
    MMVII_INTERNAL_ASSERT_tiny(!mVectPhisCol.empty(),"Error: run ComputeAgregatedAngles() before LocalPhiToLinePrecise()");

    float aLineApprox = LocalPhiToLineApprox(aPhi);
    if ((aLineApprox<0) || (aLineApprox>=mNbLine))
        return aLineApprox;
    for (int i=0; i<5;++i)
    {
        int aLineBefore = (int)aLineApprox;
        int aLineAfter = (int)aLineApprox + 1;
        if ((aLineBefore<0) || (aLineBefore>=mNbLine))
            return aLineApprox;
        if ((aLineAfter<0) || (aLineAfter>=mNbLine))
            return aLineApprox;
        float aPhiBefore = mVectPhisCol[aLineBefore];
        float aPhiAfter = mVectPhisCol[aLineAfter];
        //std::cout<<"iter "<<aLineApprox<<"\n";
        aLineApprox = aLineBefore + (aPhi-aPhiBefore)/(aPhiAfter-aPhiBefore)*(aLineAfter-aLineBefore);
    }
    return aLineApprox;
}

float cTLSImporter::LocalThetaToColPrecise(float aTheta) const
{
    MMVII_INTERNAL_ASSERT_tiny(!mVectThetasLine.empty(),"Error: run ComputeAgregatedAngles() before LocalThetaToColPrecise()");

    float aColApprox = LocalThetaToColApprox(aTheta);
    if ((aColApprox<0) || (aColApprox>=mNbCol))
        return aColApprox;
    for (int i=0; i<5;++i)
    {
        int aColBefore = (int)aColApprox;
        int aColAfter = (int)aColApprox + 1;
        if ((aColBefore<0) || (aColBefore>=mNbCol))
            return aColApprox;
        if ((aColAfter<0) || (aColAfter>=mNbCol))
            return aColApprox;
        float aThetaBefore = mVectThetasLine[aColBefore];
        float aThetaAfter = mVectThetasLine[aColAfter];
        aColApprox = aColBefore + (aTheta-aThetaBefore)/(aThetaAfter-aThetaBefore)*(aColAfter-aColBefore);
    }
    return aColApprox;
}


cPt2dr cTLSImporter::Cam3DtoRasterAngle(const cPt3dr &aPtCam3DInput) const
{
    //std::cout<<"Cam3DtoRasterAngle: "<<aPt3DInput<<"\n";
    cPt3dr aPtCam3DInputNorm = aPtCam3DInput/Norm2(aPtCam3DInput);
    cProj_EquiRect aProjEquiRect(2*M_PI);
    auto aThetaPhi = cPt2dr::FromStdVector(aProjEquiRect.Proj(aPtCam3DInputNorm.ToStdVector()));
    return aThetaPhi;
}
/*    cPt2dr aP2d_approx;
    aP2d_approx.x() = LocalThetaToColApprox(aThetaPhi.x());
    aP2d_approx.y() = LocalPhiToLineApprox(aThetaPhi.y());
    //TODO: iterative search around aP2d_approx in X/Z and Y/Z rasters
    cPt2dr aP2d = aP2d_approx;
    std::cout<<"  => "<<aThetaPhi<<"  => "<<aP2d<<"\n";
    return aP2d;
}*/

std::string cTLSImporter::DefaultPoseName(const std::string & aDirTLSRasters, const std::string & aLidarId)
{
    return aDirTLSRasters + "PoseFromCloudFile-" + aLidarId + ".xml";
}

void cTLSImporter::MakeIdImage(const std::string & aNameFile) const
{

    const int aTargetWidth = 800;
    int aFactor = NbCol()/aTargetWidth;
    if (aFactor<1)
        aFactor = 1;
    auto aIdIm = cIm2D<tU_INT1>(cPt2di((NbCol()+aFactor-1)/aFactor, (NbLine()+aFactor-1)/aFactor+1), 0, eModeInitImage::eMIA_Null);
    auto & aIdImData = aIdIm.DIm();

    tREAL8 aDistMin = INFINITY;
    tREAL8 aDistMax = 0.;
    tREAL8 aIntensMin = INFINITY;
    tREAL8 aIntensMax = 0.;
    for (size_t i=0; i<mVectPtsTPD.size(); ++i)
    {
        tREAL8 aDist = mVectPtsTPD[i].z();
        if (aDist==0)
            continue;

        if (aDist<aDistMin)
            aDistMin = aDist;
        if (aDist>aDistMax)
            aDistMax = aDist;

        if (HasIntensity())
        {
            tREAL8 aIntens = mVectPtsIntens[i];
            if (aIntens<aIntensMin)
                aIntensMin = aIntens;
            if (aIntens>aIntensMax)
                aIntensMax = aIntens;
        }
    }
    //StdOut() <<"D: "<<aDistMin<<"-"<<aDistMax<<", I:"<<aIntensMin<<"-"<<aIntensMax<<"\n";

    for (size_t i=0; i<mVectPtsTPD.size(); ++i)
    {
        if (((mVectPtsLine[i] % aFactor) == 0)
            && ((mVectPtsCol[i] % aFactor) == 0))
        {
            cPt2di aPcl(mVectPtsCol[i],mVectPtsLine[i]);

            float aValDist = 127 * (1+cos(2*M_PI*10*(mVectPtsTPD[i].z()-aDistMin)/(aDistMax-aDistMin)));
            float aVal = HasIntensity() ? 255.*(mVectPtsIntens[i]-aIntensMin)/(aIntensMax-aIntensMin) :  aValDist;
            if (aVal<0)
                aVal =0;
            if (aVal>255)
                aVal = 255;
            aIdImData.SetV(aPcl/aFactor, aVal);
        }
    }

    aIdImData.ToFile(aNameFile);
}



//-----------------------------------------------------------------------

cTLS::cTLS(const std::string & aNameFile, const std::string & aStationName,
                           const std::string & aScanName, const tPose & aPose, cPerspCamIntrCalib * aCalib,
                           cRotation3D<tREAL8> aRotInput2Raster, tREAL8 aSigma, const std::string &aDataDir) :
    cSensorCamPC(aNameFile, aPose, aCalib),
    mStationName(aStationName),
    mScanName(aScanName),
    mDataDir(aDataDir),
    mRasterDistancePath(),mRasterDistance(mRasterDistancePath),
    mRasterIntensityPath(),mRasterIntensity(mRasterIntensityPath),
    mRasterMaskPath(),mRasterMask(mRasterMaskPath),
    mRasterThetaPath(),mRasterTheta(mRasterThetaPath),
    mRasterPhiPath(),mRasterPhi(mRasterPhiPath),
#ifdef EXPORT_RASTER_XYZ
    mRasterXPath(),mRasterX(mRasterXPath),
    mRasterYPath(),mRasterY(mRasterYPath),
    mRasterZPath(),mRasterZ(mRasterZPath),
#endif
    mSigma(aSigma),
    mRotInput2Raster(aRotInput2Raster),
    mTriangulation(nullptr),
    mEqDistColinearityDist(nullptr)
{

}

cTLS::~cTLS()
{
    if (mTriangulation)
        delete mTriangulation;
    for (auto & [aDistMin, aSz, aInterp] : mVInterpN)
        delete aInterp;
}

std::string cTLS::GetIdSuffix()
{
    return ".tsl.gif";
}

std::string cTLS::GetIdSuffixRegex()
{
    return "\\.tsl\\.gif";
}

bool cTLS::DoAddCalibToUk() const
{
    return false; // F and PP fixed on lidar for now
}

std::tuple<double, double, cPt3dr, cPt2dr> cTLS::getDistSigmaNormalPlanGrad(cPt2dr aCenter, const cPixBox<2> & aPixBox, bool aVerbose) const
{
    // plan equation in instr coords: normal.P + d0 = 0
    // d0 distance to origin
    // normal.P + d0 = 0  =>  normal.d.u + d0 = 0  (u=unitary direction vector, d=distance)
    // =>  d = -d0/(normal.u)

    // returns : distance to plan, sigma dist to plan, plan normal gnd, plan gradient in col-row, test if valid!

    //static std::pair<cPlane3D,tREAL8> LSQEstimate(const std::vector<cPt3dr> & aP0,const std::vector<tREAL8>* =nullptr);

    cPt3dr aCenterTPD = Image2ThetaPhiDist(aCenter);
    double aXfactor = 1./cos(aCenterTPD.y());


    std::vector<cPt3dr> aVPtCam;
    for (auto & aPt : aPixBox)
    {
        cPt2di aPtFix(aCenter.x()+(aPt.x()-aCenter.x())*aXfactor,aPt.y());
        if (IsValidPoint(aPtFix))
            aVPtCam.push_back(Image2Camera3D(aPtFix));
    }
    if (aVerbose)
    {
        std::cout<<"aXfactor="<<aXfactor<<"\n";
        std::cout<<"aVPtCam.size(): "<<aVPtCam.size()<<"\n";
        double aXmin=aVPtCam.front().x();
        double aXmax=aVPtCam.front().x();
        double aYmin=aVPtCam.front().y();
        double aYmax=aVPtCam.front().y();
        double aZmin=aVPtCam.front().z();
        double aZmax=aVPtCam.front().z();
        for (auto &aP:aVPtCam)
        {
            //std::cout<<" "<<aP;
            if (aXmin>aP.x()) aXmin=aP.x();
            if (aXmax<aP.x()) aXmax=aP.x();
            if (aYmin>aP.y()) aYmin=aP.y();
            if (aYmax<aP.y()) aYmax=aP.y();
            if (aZmin>aP.z()) aZmin=aP.z();
            if (aZmax<aP.z()) aZmax=aP.z();
        }
        std::cout<<"MinMax: "<<aXmin<<" "<<aXmax<<"   "<<aYmin<<" "<<aYmax<<"   "<<aZmin<<" "<<aZmax<<"\n";
        //std::cout<<"\n";
        volatile int a=5;
        std::cout<<a;
    }

    double aDistPlan = NAN;
    double aDistSigma = NAN;
    cPt3dr aNinstr = cPt3dr::Dummy();
    cPt3dr aNormalGnd = cPt3dr::Dummy();
    double aD0 = NAN;
    cPt2dr aGradDist_cr = cPt2dr::Dummy();

    if (aVPtCam.empty() || (!IsValidPoint(aCenter)))
    {
        return std::make_tuple(aDistPlan,aDistSigma,aNormalGnd,aGradDist_cr); // error
    }
    if (aVPtCam.size()<3)
    {
        aDistPlan = Image2Distance(aCenter);
        aDistSigma = Sigma();
        aNinstr = Image2NormalInstr1Pt(aCenter); // always in the correct direction
        aD0 = -Scal(aNinstr, Image2Camera3D(aCenter));
        // which interpolator to use for Target extract?
    } else {
        //std::cout<<"Box "<<aPixBox<<" => "<<aPixBox.Sz().x()*aPixBox.Sz().y()
        //          <<" usable "<<aVPtCam.size()<<" "<<(100.*aVPtCam.size())/(aPixBox.Sz().x()*aPixBox.Sz().y())<<"%\n";
        auto [aPlane3D, aRes] = cPlane3D::LSQEstimate(aVPtCam,nullptr);
        // we test 2 methods to get distances => same results
        //auto anInter = aPlane3D.Inter({0,0,0}, Image2Camera3D(aCenter));
        //aDist = Norm2(anInter);
        aNinstr = aPlane3D.AxeK();
        if (aVerbose)
        {
            std::cout<<"aPlane3D: "<<aPlane3D.AxeI()<<" "<<aPlane3D.AxeJ()<<" "<<aPlane3D.AxeK()<<" "<<aPlane3D.P0()<<"\n";
            std::cout<<"aNinstr: "<<aNinstr<<"\n";
            std::cout<<"Plan res: "<<aRes<<"\n";
        }
        MMVII_INTERNAL_ASSERT_tiny(Norm2(aNinstr)-1<1e-5 ,"Norm norm");
        if (Scal(aNinstr,Image2Camera3D(aCenter))>0) // the plan normal may be in inverse dir from instr
            aNinstr = -aNinstr; //TODO il faut changer autre chose ?
        aD0 = -Scal(aNinstr,aPlane3D.P0()); // can't use -Scal(aNinstr, Image2Camera3D(aCenter)), since Image2Camera3D(aCenter) is not exactly on the plan

        auto aImgCenterNormalized = Image2Camera3D(aCenter);
        if (Norm2(aImgCenterNormalized)>0)
        {
            aImgCenterNormalized = aImgCenterNormalized / Norm2(aImgCenterNormalized);
            aDistPlan = -aD0/Scal(aNinstr,aImgCenterNormalized);
        }
        else
            aDistPlan = NAN;

        aDistSigma = (aRes+Sigma())/2.;
    }

    // gradient computation: finite diff
    auto DistPlanAt = [&](const cPt2dr& aP) -> double {
        cPt3dr aQ = Image2Camera3D(aP);
        if (Norm2(aQ)==0.)
            return NAN;
        cPt3dr u = aQ / Norm2(aQ);
        return -aD0 / Scal(aNinstr, u);
    };

    cPt2dr aPtL = cPt2dr::Dummy();
    cPt2dr aPtR = cPt2dr::Dummy();
    cPt2dr aPtU = cPt2dr::Dummy();
    cPt2dr aPtD = cPt2dr::Dummy();
    for (int diff=1; diff<5; ++diff)
    {
        if ((!aPtL.IsValid()) && IsValidPoint(aCenter - cPt2dr(diff*aXfactor,0)))
            aPtL = aCenter - cPt2dr(diff,0);
        if ((!aPtR.IsValid()) && IsValidPoint(aCenter + cPt2dr(diff*aXfactor,0)))
            aPtR = aCenter + cPt2dr(diff,0);
        if ((!aPtU.IsValid()) && IsValidPoint(aCenter - cPt2dr(0,diff)))
            aPtU = aCenter - cPt2dr(0,diff);
        if ((!aPtD.IsValid()) && IsValidPoint(aCenter + cPt2dr(0,diff)))
            aPtD = aCenter + cPt2dr(0,diff);
    }
    if (!aPtL.IsValid()) aPtL = aCenter;
    if (!aPtR.IsValid()) aPtR = aCenter;
    if (!aPtU.IsValid()) aPtU = aCenter;
    if (!aPtD.IsValid()) aPtD = aCenter;

    // if coincident points, will give NaN
    aGradDist_cr.x() = (DistPlanAt(aPtR) - DistPlanAt(aPtL)) / (aPtR.x()-aPtL.x());
    aGradDist_cr.y() = (DistPlanAt(aPtD) - DistPlanAt(aPtU)) / (aPtD.y()-aPtU.y());

    if (aVerbose)
    {
        std::cout<<"D: "<<aPtD<<" "<<DistPlanAt(aPtD)<<"  U: "<<aPtU<<" "<<DistPlanAt(aPtU)<<"\n";
        auto aQ = Image2Camera3D(aPtU);
        cPt3dr u = aQ / Norm2(aQ);
        std::cout<<"u="<<u<<" aNinstr="<<aNinstr<<"  Scal(aNinstr, u)="<<Scal(aNinstr, u)
                  <<"  -aD0 / Scal(aNinstr, u)="<<-aD0 / Scal(aNinstr, u)<<"\n";
    }
    //std::cout<<aPtL<<" "<<aPtR<<" "<<aPtU<<" "<<aPtD<<" "<<(aPtR.x()-aPtL.x())<<" "<<(aPtD.y()-aPtU.y())<<" "<<aGradDist_cr<<"\n";

    aNormalGnd = Pose().Rot().Value(aNinstr);

    return std::make_tuple(aDistPlan,aDistSigma,aNormalGnd,aGradDist_cr);
}

std::pair<int, cDiffInterpolator1D *> cTLS::getNormalInterpolator(const cPt2dr & aPt) const
{
    MMVII_INTERNAL_ASSERT_tiny(!mVInterpN.empty(),"mVInterpN not init")

    auto aSelInt = mVInterpN.front();  // if impossible to get dist, return any interpolator
    if (GetRasterDistance().InsideBL(aPt))
    {
        double aDist = Image2Distance(aPt);
        size_t i = 0;
        while ((i<mVInterpN.size()) && (aDist>std::get<0>(mVInterpN[i])))
            ++i;
        if (i>0)
            aSelInt = mVInterpN.at(i-1);
    }

    return {std::get<1>(aSelInt), std::get<2>(aSelInt)};
}

void cTLS::Show() const
{
    cSensorCamPC::Show();
    StdOut()<<"   Station: " << mStationName << std::endl;
    StdOut()<<"   Scan   : " << mScanName << std::endl;
}

void cTLS::initInterpolators()
{
    // init interpolators
    mVInterpN.clear();
    double aNormalPrec = 5. * M_PI / 180.;
    std::vector< std::pair<double,double>> aV_Start_Mid_dist_class = {{0,1.25},{2,4},{6,12}}; // distances classes for normal interpolator (start and middle)
    //std::vector<std::string> aParamInterpolN = {"Scale","3","1000","Linear"};
    std::vector<std::string> aParamInterpolN = {"Scale","3","1000","Cubic","-0.5"};
    //std::cout<<"InterpolN "<<NameImage()<<": ";
    for (auto & [aStart,aMid]: aV_Start_Mid_dist_class)
    {
        int aSz = pow(mSigma/(tan(aNormalPrec)*aMid*1./InternalCalib()->F()),2./3.)+1;
        aParamInterpolN[1] = std::to_string(aSz);
        //std::cout<<aSz<<" ";
        mVInterpN.emplace_back(aStart,aSz,cDiffInterpolator1D::AllocFromNames(aParamInterpolN));
    }
    //std::cout<<"\n";
}

cTLS * cTLS::FromFile(const std::string & aNameScanOriFile, const std::string & aDataDir, bool aSVP)
{
    if ( aSVP && (!ExistFile(aNameScanOriFile) || IsDirectory(aNameScanOriFile)) )
    {
        return nullptr;
    }

    cTLS * aRes = new cTLS("NONE","?","?",tPoseR::Identity(),nullptr,tRotR::Identity(),NAN,aDataDir);
    ReadFromFile(*aRes, aNameScanOriFile);

    cPerspCamIntrCalib* aCalib = cPerspCamIntrCalib::FromFile(DirOfPath(aNameScanOriFile)
                                                              + aRes->mTmpNameCalib + "." + GlobTaggedNameDefSerial());
    aRes->mInternalCalib = aCalib;

    aRes->initInterpolators();

    return aRes;
}


cPt3dr cTLS::Image2InputXYZ(cPt2di aRasterPxI) const
{
    cPt2dr aRasterPx = ToR(aRasterPxI);
    InternalCalib()->FixLoopPixelsInImage(aRasterPx);
    aRasterPxI = ToI(aRasterPx);
#ifdef EXPORT_RASTER_XYZ
    auto & aRasterXData = GetRasterX();
    auto & aRasterYData = GetRasterY();
    auto & aRasterZData = GetRasterZ();
    if (!aRasterXData.Inside(aRasterPxI))
        return {0.,0.,0.};
    return cPt3dr{
        aRasterXData.GetV(aRasterPxI),
        aRasterYData.GetV(aRasterPxI),
        aRasterZData.GetV(aRasterPxI)
    };
#else
    auto & aRasterTData = GetRasterTheta();
    auto & aRasterPData = GetRasterPhi();
    auto & aRasterDData = GetRasterDistance();
    if (!aRasterDData.Inside(aRasterPxI))
        return {0.,0.,0.};
    return ToR(spher2cart(cPt3df(
                aRasterTData.GetV(aRasterPxI),
                aRasterPData.GetV(aRasterPxI),
                aRasterDData.GetV(aRasterPxI)
    )));
#endif
};

cPt3dr cTLS::Image2InputXYZ(cPt2dr aRasterPx) const
{
    InternalCalib()->FixLoopPixelsInImage(aRasterPx);
#ifdef EXPORT_RASTER_XYZ
    auto & aRasterXData = GetRasterX();
    auto & aRasterYData = GetRasterY();
    auto & aRasterZData = GetRasterZ();
    if (!aRasterXData.InsideBL(aRasterPx))
        return {0.,0.,0.};
    return cPt3dr{
        aRasterXData.GetVBL(aRasterPx),
        aRasterYData.GetVBL(aRasterPx),
        aRasterZData.GetVBL(aRasterPx),
    };
#else
    auto & aRasterTData = GetRasterTheta();
    auto & aRasterPData = GetRasterPhi();
    auto & aRasterDData = GetRasterDistance();
    if (!aRasterDData.InsideBL(aRasterPx))
        return {0.,0.,0.};
    return ToR(spher2cart(cPt3df(
        aRasterTData.GetVBL(aRasterPx),
        aRasterPData.GetVBL(aRasterPx),
        aRasterDData.GetVBL(aRasterPx)
        )));
#endif
}

cPt3dr cTLS::Image2InputXYZ_InterpoleDist(cPt2dr aRasterPx,
                                                  const cInterpolator1D *anInterpol) const
{
    cPt3dr aPtXYZ = Image2InputXYZ(aRasterPx);
    tREAL8 aDistFactor = Image2DistanceInterpol(aRasterPx, anInterpol) / Norm2(aPtXYZ);
    aPtXYZ = aPtXYZ * aDistFactor;
    return aPtXYZ;
}

cPt3dr cTLS::Image2Ground(const cPt2di & aRasterPxI) const
{
    cPt2dr aRasterPx = ToR(aRasterPxI);
    return Image2Ground(aRasterPx);
}

cPt3dr cTLS::Image2Ground(cPt2dr aRasterPx) const
{
    InternalCalib()->FixLoopPixelsInImage(aRasterPx);
    cPt3dr aCam3DPt = Image2Camera3D(aRasterPx);
    return Pose().Value(aCam3DPt);
}

cPt3dr cTLS::Image2Ground_InterpoleDist(cPt2dr aRasterPx,
                                                const cInterpolator1D *anInterpol) const
{
    InternalCalib()->FixLoopPixelsInImage(aRasterPx);
    cPt3dr aCam3DPt = Image2Camera3D_InterpoleDist(aRasterPx, anInterpol);
    return Pose().Value(aCam3DPt);
}

tREAL4 cTLS::Image2Distance(cPt2dr aRasterPx) const
{
    InternalCalib()->FixLoopPixelsInImage(aRasterPx);
    return GetRasterDistance().GetVBL(aRasterPx);
}

tREAL4 cTLS::Image2DistanceInterpol(cPt2dr aRasterPx, const cInterpolator1D *anInterpol) const
{
    InternalCalib()->FixLoopPixelsInImage(aRasterPx);
    return GetRasterDistance().GetValueInterpol(*anInterpol, aRasterPx);
}

cPt3dr cTLS::ImageAndDepth2Ground(const cPt3dr & aPIm3) const
{
    cPt3dr aCam3DPt = Image2Camera3D(Proj(aPIm3));
    auto aPtCamNorm = Norm2(aCam3DPt);
    if (aPtCamNorm>0)
    {
        // can use rasters
        cPt3dr aCam3DPtDist = aCam3DPt/aPtCamNorm * aPIm3.z();
        return Pose().Value(aCam3DPtDist);
    } else {
        return cSensorCamPC::ImageAndDepth2Ground(aPIm3);
    }
}

cPt3dr cTLS::Image2Camera3D_InterpoleDist(const cPt2dr & aRasterPx,
                                                  const cInterpolator1D *anInterpol) const
{
    cPt3dr aPtInput3D = Image2InputXYZ_InterpoleDist(aRasterPx, anInterpol);
    cPt3dr aPtCam3D = mRotInput2Raster.Value(aPtInput3D);
    return aPtCam3D;
}


std::tuple<tREAL8,tREAL8,tREAL8> cTLS::AvgDistNbValidAndNbNotMasked() const
{
    // take mean squared or cubed dist?
    tREAL16 aAvg = 0.;
    int aNb = 0;
    int aNbNotMasked = 0;
    for (int l = 0 ; l < PixelDomain().Sz().y(); l++)
        for (int c = 0 ; c < PixelDomain().Sz().x(); c++)
        {
            auto aDist = GetRasterDistance().GetV(cPt2di(c, l));
            if (aDist>0)
            {
                aAvg+=aDist*aDist;//*aDist;
                ++aNb;
            }
            if (!IsMaskedPoint(cPt2dr(c, l)))
                ++aNbNotMasked;
        }
    //return {pow(aAvg/aNb,1./2.), aNb, aNbNotMasked};
    return {sqrt(aAvg/aNb), aNb, aNbNotMasked};
}


/// normal in sensor frame
cPt3dr cTLS::Image2NormalInstr1Pt(const cPt2dr & aRasterPx) const
{
    //std::cout<<"normal for im pt "<<aRasterPx<<"\n";
    //std::cout<<"gnd pt "<<Image2Ground(aRasterPx)<<"\n";
    //std::cout<<"instr vect "<<Image2Camera3D(aRasterPx)<<"\n";
    //std::cout<<"TPD vect "<<Image2ThetaPhiDist(aRasterPx)<<"\n";

    // all computation is done in Raster frame
    const cDataGenUnTypedIm<2> & aGenDImDist = GetRasterDistance();
    const auto [aSz,aInterpN] = getNormalInterpolator( aRasterPx);
    if (!aGenDImDist.InsideInterpolator(*aInterpN,aRasterPx,0.0))
        return cPt3dr::Dummy();
    auto [aDist, aDistGr] = aGenDImDist.GetValueAndGradInterpol(*aInterpN,aRasterPx);
    auto aTPD = Image2ThetaPhiDist(aRasterPx);
    // differencial of cartesian point regarding theta and phi
    // x = d cos(phi) sin(theta)
    // y = d sin(phi)
    // z = d cos(phi) cos(theta)

    //std::cout<<"recalcul instr "<<aTPD.z() * cos(aTPD.y()) * sin(aTPD.x())
    //    <<" "<<aTPD.z() * sin(aTPD.y())<<" "<<aTPD.z() * cos(aTPD.y()) * cos(aTPD.x())<<"\n";


    tREAL8 aDiffDistTheta = aDistGr.x() * InternalCalib()->F();
    tREAL8 aDiffDistPhi   = aDistGr.y() * InternalCalib()->F();
    cPt3dr aDiffPtTheta(
        aTPD.z() * cos(aTPD.y()) * cos(aTPD.x()) + aDiffDistTheta * cos(aTPD.y()) * sin(aTPD.x()),
        aDiffDistTheta * sin(aTPD.y()),
        -aTPD.z() * cos(aTPD.y()) * sin(aTPD.x()) + aDiffDistTheta * cos(aTPD.y()) * cos(aTPD.x())
        );
    cPt3dr aDiffPtPhi(
        -aTPD.z() * sin(aTPD.y()) * sin(aTPD.x()) + aDiffDistPhi * cos(aTPD.y()) * sin(aTPD.x()),
        aTPD.z() * cos(aTPD.y()) + aDiffDistPhi * sin(aTPD.y()),
        -aTPD.z() * sin(aTPD.y()) * cos(aTPD.x()) + aDiffDistPhi * cos(aTPD.y()) * cos(aTPD.x())
        );
    cPt3dr aN = aDiffPtTheta ^ aDiffPtPhi;
    tREAL8 aNNorm = Norm2(aN);
    if (aNNorm>0.)
        aN = aN / aNNorm;
    //std::cout<<"Dist v dx dy "<<aDist<<" "<<aDiffDistTheta<<" "<<aDiffDistPhi<<"\n";
    //std::cout<<"Normal in Raster frame: "<<aN<<"\n";
    //std::cout<<"Normal in Ground frame: "<<Pose().Rot().Value(aN)<<"\n";


    // test with std::pair<cPlane3D,tREAL8> LSQEstimate(co
    return -aN;
}


double cTLS::Image2Intensity(cPt2di aRasterPx) const
{
    return GetRasterIntensity()?GetRasterIntensity()->GetV(aRasterPx)/255.:0.5;
}


void cTLS::TriangulateRegular(const std::string & aVisuPath, int aFactor)
{
    if (mTriangulation)
        delete mTriangulation;

    //ScopedTimer aTimer("ToTriangulation3DRegular");
    tREAL8 aLimitCosTriangles = 0.999;
    tREAL8 aLimitLenOnMinDist = 50/InternalCalib()->F();
    //TODO remove triangles too much in view direction?

    //TODO make triangulation in instrument frame, add pose later?
    std::vector<cPt3dr> aVPt3D;
    std::vector<cPt2di> aVPt2D;
    std::vector<bool>   aVPtOk;
    std::vector<cPt3di> aVFace;
    MMVII_INTERNAL_ASSERT_tiny(aFactor>0, "Error factor triangulation")

    int aNewW = int((PixelDomain().Sz().x()-1)/aFactor) + 1;
    int aNewH = int((PixelDomain().Sz().y()-1)/aFactor) + 1;
    aVPt3D.reserve(aNewH*aNewW);
    aVPt2D.reserve(aNewH*aNewW);
    aVPtOk.reserve(aNewH*aNewW);
    aVFace.reserve(aVPt3D.capacity()*2);

    for (int l = 0 ; l < PixelDomain().Sz().y(); l+=aFactor)
        for (int c = 0 ; c < PixelDomain().Sz().x(); c+=aFactor)
        {
            aVPt3D.push_back(Image2Ground(cPt2di(c, l))); // or Image2Camera3D
            aVPt2D.push_back(cPt2di(c, l));
            aVPtOk.push_back(IsValidPoint(cPt2dr(c, l)));
        }

    // TODO do not make triangle if any point inside triangle is masked
    for (int l = 0 ; l < aNewH-1; ++l)
        for (int c = 0 ; c < aNewW-1; ++c)
        {
            int aK0 = l*aNewW+c;
            const std::array<std::array<int,3>,2> aVKs = {{{aK0, aK0+aNewW, aK0+1}, {aK0+1, aK0+aNewW, aK0+1+aNewW}}};
            for (auto & [aKa, aKb, aKc]: aVKs)
            {
                if (aVPtOk[aKa] && aVPtOk[aKb] && aVPtOk[aKc])
                {
                    // do not use elongated triangles
                    auto aAB = aVPt3D[aKb]-aVPt3D[aKa];
                    auto aBC = aVPt3D[aKc]-aVPt3D[aKb];
                    auto aCA = aVPt3D[aKa]-aVPt3D[aKc];
                    tREAL4 aLenAB = Norm2(aAB);
                    tREAL4 aLenBC = Norm2(aBC);
                    tREAL4 aLenCA = Norm2(aCA);
                    tREAL4 aABdotBC = Scal(aAB,aBC);
                    tREAL4 aBCdotCA = Scal(aBC,aCA);
                    tREAL4 aCAdotAB = Scal(aCA,aAB);
                    if (fabs(aABdotBC) / (aLenAB*aLenBC) > aLimitCosTriangles)
                        continue;
                    if (fabs(aBCdotCA) / (aLenBC*aLenCA) > aLimitCosTriangles)
                        continue;
                    if (fabs(aCAdotAB) / (aLenCA*aLenAB) > aLimitCosTriangles)
                        continue;
                    // check size vs distance
                    tREAL4 aDistA = GetRasterDistance().GetV(cPt2di(aVPt2D[aKa].x(), aVPt2D[aKa].y()));
                    tREAL4 aDistB = GetRasterDistance().GetV(cPt2di(aVPt2D[aKb].x(), aVPt2D[aKb].y()));
                    tREAL4 aDistC = GetRasterDistance().GetV(cPt2di(aVPt2D[aKc].x(), aVPt2D[aKc].y()));
                    tREAL4 aMaxLen = std::max({aLenAB, aLenBC, aLenCA});
                    tREAL4 aMinDist = std::min({aDistA, aDistB, aDistC});
                    //std::cout<<aMaxLen <<" / "<<aMinDist << " = " << aMaxLen/aMinDist << " > " << aLimitLenOnMinDist << ": " << (aMaxLen/aMinDist > aLimitLenOnMinDist) <<"\n";
                    if (aMaxLen/aMinDist > aLimitLenOnMinDist)
                        continue;
                    aVFace.push_back(cPt3di(aKa, aKb, aKc));
                }
            }
        }

    mTriangulation = new cTriangulation3D<tREAL8>(aVPt3D, aVFace);
    StdOut() <<"Scan triangulation regular "<< mStationName+"_"+mScanName <<": "<<aVPt3D.size()<<" pts, "<<aVFace.size()<<" faces\n";
    mTriangulation->WriteFile(aVisuPath + mStationName+"_"+mScanName+"_regular.ply",true);
}


void cTLS::Triangulate(const std::string & aVisuPath, int aFactor)
{
    if (mTriangulation)
        delete mTriangulation;

    //ScopedTimer aTimer("ToTriangulation3D");
    tREAL8 aLimitCosTriangles = 0.9999;
    tREAL8 aLimitLenOnMinDist = 0.2;
    //TODO make triangulation in instrument frame, add pose later?
    std::vector<cPt2dr> aVPt2D; // get regular points in 2D
    std::vector<cPt3dr> aVPt3D; // swap points 2D for 3D
    std::vector<cPt3di> aVFaceFiltered; // keep good 3D triangles
    MMVII_INTERNAL_ASSERT_tiny(aFactor>0, "Error factor triangulation")

    int aNewW = int((PixelDomain().Sz().x()-1)/aFactor) + 1;
    int aNewH = int((PixelDomain().Sz().y()-1)/aFactor) + 1;
    // maximum sizes
    aVPt3D.reserve(aNewH*aNewW);
    aVPt2D.reserve(aNewH*aNewW);
    aVFaceFiltered.reserve(aVPt3D.capacity()*2);

    // get 2d points
    for (int l = 0 ; l < PixelDomain().Sz().y(); l+=aFactor)
        for (int c = 0 ; c < PixelDomain().Sz().x(); c+=aFactor)
        {
            if (GetRasterDistance().GetV(cPt2di(c, l))>1e-4)
                aVPt2D.push_back(cPt2dr(c, l));
        }

    // triangulation
    cTriangulation2D<tREAL8> aTriRaster(aVPt2D);
    aTriRaster.MakeDelaunay();

    // get 3D corresponding points
    for (auto & aPt2d: aVPt2D)
        aVPt3D.push_back(Image2Ground(cPt2di(aPt2d.x(),aPt2d.y())));

    for (const auto & aFace: aTriRaster.VFaces())
    {
        const int & aKa = aFace.x();
        const int & aKb = aFace.y();
        const int & aKc = aFace.z();
        auto aAB = aVPt3D[aKb]-aVPt3D[aKa];
        auto aBC = aVPt3D[aKc]-aVPt3D[aKb];
        auto aCA = aVPt3D[aKa]-aVPt3D[aKc];

        // check angles
        tREAL4 aLenAB = Norm2(aAB);
        tREAL4 aLenBC = Norm2(aBC);
        tREAL4 aLenCA = Norm2(aCA);
        tREAL4 aABdotBC = Scal(aAB,aBC);
        tREAL4 aBCdotCA = Scal(aBC,aCA);
        tREAL4 aCAdotAB = Scal(aCA,aAB);
        if (fabs(aABdotBC) / (aLenAB*aLenBC) > aLimitCosTriangles)
            continue;
        if (fabs(aBCdotCA) / (aLenBC*aLenCA) > aLimitCosTriangles)
            continue;
        if (fabs(aCAdotAB) / (aLenCA*aLenAB) > aLimitCosTriangles)
            continue;

        // check size vs distance
        tREAL4 aDistA = GetRasterDistance().GetV(cPt2di(aVPt2D[aKa].x(), aVPt2D[aKa].y()));
        tREAL4 aDistB = GetRasterDistance().GetV(cPt2di(aVPt2D[aKb].x(), aVPt2D[aKb].y()));
        tREAL4 aDistC = GetRasterDistance().GetV(cPt2di(aVPt2D[aKc].x(), aVPt2D[aKc].y()));
        tREAL4 aMaxLen = std::max({aLenAB, aLenBC, aLenCA});
        tREAL4 aMinDist = std::min({aDistA, aDistB, aDistC});
        if (aMaxLen/aMinDist > aLimitLenOnMinDist)
            continue;
        aVFaceFiltered.push_back(aFace);
    }

    mTriangulation = new cTriangulation3D<tREAL8>(aVPt3D, aVFaceFiltered);
    //StdOut() <<"Scan triangulation "<< mStationName+"_"+mScanName <<": "<<aVPt3D.size()<<" pts, "<<aVFaceFiltered.size()<<" faces\n";
    mTriangulation->WriteFile(aVisuPath + mStationName+"_"+mScanName+".ply",true);

}

cTriangulation3D<tREAL8> * cTLS::getTriangulation() const
{
    return mTriangulation;
}

std::string  cTLS::V_PrefixName() const { return PrefixName() ; }
std::string  cTLS::PrefixName()  { return "TLS";}

std::string  cTLS::Pat2Sup(const std::string & aPatSelect)
{
    return "Ori-" + cTLS::PrefixName() + "-" + aPatSelect + "\\." + GlobTaggedNameDefSerial();
}

bool cTLS::IsValidPoint(const cPt2dr &aRasterPx) const
{
    // use a criteria exactly compatible with Image2InputXYZ()
    return Image2InputXYZ(aRasterPx)!=cPt3dr(0.,0.,0.);
    /*auto & aDistanceImData = GetRasterDistance();
    return aDistanceImData.InsideBL(aRasterPx)
           && (aDistanceImData.GetV(cPt2di(aRasterPx.x()+0.5,aRasterPx.y()+0.5))>0);*/
}

bool cTLS::IsValidPoint(const cPt2di &aRasterPx) const
{
    auto & aDistanceImData = GetRasterDistance();
    return aDistanceImData.Inside(aRasterPx)
           && (aDistanceImData.GetV(aRasterPx)>0);
}


bool cTLS::IsMaskedPoint(const cPt2dr &aRasterPx) const
{
    auto & aMaskImData = GetRasterMask();
    return aMaskImData.InsideBL(aRasterPx)
           && (aMaskImData.GetV(cPt2di(aRasterPx.x()+0.5,aRasterPx.y()+0.5))==0);
}


tREAL8 cTLS::Sigma() const
{
    return mSigma;
}

const std::vector<cPt2di> & cTLS::PatchCenters() const
{
    return mPatchCenters;
}

void cTLS::FixPtPxLoopAroundPP(cPt2dr &aPtPx) const
{
    tREAL8 aW2piInPixels = InternalCalib()->MapPProj2Im().F()*2*M_PI;
    auto aDX = aPtPx.x() - InternalCalib()->MapPProj2Im().PP().x();
    if (aDX>aW2piInPixels/2)
        aPtPx.x() -=  aW2piInPixels;
    if (aDX<-aW2piInPixels/2)
        aPtPx.x() +=  aW2piInPixels;
}

cPt2dr cTLS::Ground2ImagePrecise(const cPt3dr & aGroundPt) const
{
    double aTargetPrecision = 1e-4;

    //std::cout<<"  Ground2ImagePrecise for point "<<aGroundPt<<"\n";
    cPt2dr aDirCam3DTheoretical = InternalCalib()->Dir_Proj()->Value(Pose().Inverse(aGroundPt));
    //std::cout<<"  UV th: "<<aDirCam3DTheoretical<<"\n";
    cPt3dr aPtRasterApprox =cSensorCamPC::Ground2ImageAndDepth(aGroundPt);
    cPt2dr aPtRaster = {aPtRasterApprox.x(), aPtRasterApprox.y()};
    FixLoopPixelsInImage(aPtRaster);

    // test if int value
    cPt2di aPtRasterRounded(round(aPtRaster.x()),round(aPtRaster.y()));
    cPt3dr aPtCam3DRounded = Image2Camera3D(aPtRasterRounded);
    if ((Norm2(aPtCam3DRounded)>0.) &&
        (Norm2(aPtRaster - cPt2dr(aPtRasterRounded.x(),aPtRasterRounded.y()))< aTargetPrecision))
    {
        // in this case Image2Camera3D will not use GetVBL => works on first and last columns
        cPt2dr aDirTest = InternalCalib()->Dir_Proj()->Value( aPtCam3DRounded );
        if (Norm2(aDirTest - aDirCam3DTheoretical)< aTargetPrecision)
        {
            //std::cout<<"  skip iter\n";
            return aPtRaster;
        }
    }

    // if approx is sufficient, no need for iter
    cPt3dr aPtCam3D = Image2Camera3D(aPtRaster);
    if (IsNull(aPtCam3D))
    {
        // we have no data for this point => use default Ground2Image
        //std::cout<<"PB Ground2ImagePrecise!!\n";
        return cPt2dr::Dummy();//cSensorCamPC::Ground2Image(aGroundPt);
    }

    cPt2dr aDirTest = InternalCalib()->Dir_Proj()->Value(aPtCam3D);
    if (Norm2(aDirTest - aDirCam3DTheoretical)< aTargetPrecision)
    {
        //std::cout<<"  skip iter\n";
        return aPtRaster;
    }

    int aMaxIter = 10;
    for (int i = 0; i<aMaxIter; ++i)
    {
        //std::cout<<"   raster: "<<aPtRaster<<"\n";
        cPt2di aPtRasterUL((int)aPtRaster.x(), (int)aPtRaster.y());
        cPt2di aPtRasterLR((int)aPtRaster.x()+1, (int)aPtRaster.y()+1);
        cPt3dr aPtCam3DUL = Image2Camera3D(aPtRasterUL);
        if (IsNull(aPtCam3DUL))
        {
            //std::cout<<"PB Ground2ImagePrecise!! "<<i<<"\n";
            return cPt2dr::Dummy(); // impossible to continue
        }
        cPt2dr aDirUL = InternalCalib()->Dir_Proj()->Value(aPtCam3DUL);
        cPt3dr aPtCam3DLR = Image2Camera3D(aPtRasterLR);
        if (IsNull(aPtCam3DLR))
        {
            //std::cout<<"PB Ground2ImagePrecise!! "<<i<<"\n";
            return cPt2dr::Dummy(); // impossible to continue
        }
        cPt2dr aDirLR = InternalCalib()->Dir_Proj()->Value(aPtCam3DLR);
        //std::cout<<"   Dirs: "<<aDirUL<<" "<<aDirLR<<"\n";
        float aDiffDirX = aDirLR.x()-aDirUL.x();
        float aDiffDirY = aDirLR.y()-aDirUL.y();
        float aBetterX =  (aDiffDirX!=0) ?
                            aPtRasterUL.x() + (aDirCam3DTheoretical.x()-aDirUL.x())/aDiffDirX
                                               *(aPtRasterLR.x()-aPtRasterUL.x())
                                        : aPtRasterUL.x();
        float aBetterY = (aDiffDirY!=0) ?
                            aPtRasterUL.y() + (aDirCam3DTheoretical.y()-aDirUL.y())/aDiffDirY
                                               *(aPtRasterLR.y()-aPtRasterUL.y())
                                        : aPtRasterUL.y();
        aPtRaster = {aBetterX, aBetterY};
        FixLoopPixelsInImage(aPtRaster);

        aPtCam3D = Image2Camera3D(aPtRaster);
        if (IsNull(aPtCam3D))
        {
            //std::cout<<"PB Ground2ImagePrecise!! "<<i<<"\n";
            return cPt2dr::Dummy(); // impossible to continue
        }
        aDirTest = InternalCalib()->Dir_Proj()->Value(aPtCam3D);
        if (Norm2(aDirTest - aDirCam3DTheoretical)< aTargetPrecision)
        {
            return aPtRaster;
        }
    }

    //std::cout<<"Ground2ImagePrecise not precise: "<<Norm2(aDirTest - aDirCam3DTheoretical)<<"\n";
    return cPt2dr::Dummy();
}

cPt2dr cTLS::Ground2Image(const cPt3dr & aGroundPt) const
{
    return Ground2ImagePrecise(aGroundPt);
}

cPt3dr cTLS::Ground2ImageAndDepth(const cPt3dr & aGroundPt) const
{
    cPt2dr aImPt = Ground2Image(aGroundPt);
    tREAL8 aDist = Image2Distance(aImPt);
    return {aImPt.x(), aImPt.y(), aDist};
}


void cTLS::ToFile(const std::string & aNameFile) const
{
    SaveInFile((*this),aNameFile);
    std::string aNameCalib = DirOfPath(aNameFile) + mInternalCalib->Name() + "." + GlobTaggedNameDefSerial();
    mInternalCalib->ToFile(aNameCalib);
}


void cTLS::ToPly(const std::string & aName, cPt2di aCropStart, cPt2di aCropEnd,
                 bool useMask,const std::string& aSupMaskFilename) const
{
    std::vector<cPt4dr> aSelectionXYZI;
    aSelectionXYZI.reserve(SzPix().x()*SzPix().y());
    auto & aMaskImData = GetRasterMask();
    const cDataIm2D<tU_INT1> * aRasterIntensityData = GetRasterIntensity();
#ifdef EXPORT_RASTER_XYZ
    auto & aRasterXData = GetRasterX();
    auto & aRasterYData = GetRasterY();
    auto & aRasterZData = GetRasterZ();
#else
    auto & aRasterTData = GetRasterTheta();
    auto & aRasterPData = GetRasterPhi();
    auto & aRasterDData = GetRasterDistance();
#endif
    if (aCropEnd==cPt2di(-1,-1))
        aCropEnd = SzPix();

    if (aCropEnd.x()<aCropStart.x())
        std::swap(aCropEnd.x(),aCropStart.x());
    if (aCropEnd.y()<aCropStart.y())
        std::swap(aCropEnd.y(),aCropStart.y());

    aCropStart.x() = std::max(aCropStart.x(),0);
    aCropStart.y() = std::max(aCropStart.y(),0);
    aCropEnd.x() = std::min(aCropEnd.x(),SzPix().x());
    aCropEnd.y() = std::min(aCropEnd.y(),SzPix().y());


    std::unique_ptr<cIm2D<tU_INT1>> aSupMask;
    if (!aSupMaskFilename.empty())
    {
        aSupMask= std::make_unique<cIm2D<tU_INT1>>(cIm2D<tU_INT1>::FromFile(aSupMaskFilename));
        MMVII_INTERNAL_ASSERT_strong(
            aSupMask.get()->DIm().Sz()==SzPix(),
            "Error, mask '" + aSupMaskFilename +
            "' do no have the same size as TLS raster " + NameImage()
        )
    }

    StdOut() << "Export " << aCropStart << " - " << aCropEnd
             << " out of " << SzPix() << "\n";
    for (int c = aCropStart.x() ; c < aCropEnd.x(); ++c)
    {
        for (int l = aCropStart.y() ; l < aCropEnd.y(); ++l)
        {
            cPt2di aPt(c, l);
            bool isUsed = true;
            if (useMask)
                isUsed = aMaskImData.GetV(aPt);
            if (aSupMask)
                isUsed = isUsed & (aSupMask.get()->DIm().GetV(aPt));
            if (isUsed)
            {
#ifdef EXPORT_RASTER_XYZ
                aSelectionXYZI.push_back(cPt4dr(aRasterXData.GetV(aPt),aRasterYData.GetV(aPt),
                                                aRasterZData.GetV(aPt),
                                                aRasterIntensityData?aRasterIntensityData->GetV(aPt):255));
#else
                cPt3df aPtXYZ = spher2cart(cPt3df(
                    aRasterTData.GetV(aPt),
                    aRasterPData.GetV(aPt),
                    aRasterDData.GetV(aPt)
                    ));
                aSelectionXYZI.push_back(cPt4dr(aPtXYZ.x(),aPtXYZ.y(),aPtXYZ.z(),
                                            aRasterIntensityData?aRasterIntensityData->GetV(aPt):255));
#endif
            } else {
                // put a 0 to keep structuration
                aSelectionXYZI.push_back(cPt4dr(0,0,0,0));
            }
        }
    }

    cMMVII_Ofs anOfs(aName,eFileModeOut::CreateText);

    bool  aMode8 =  false;

    std::string aSpecCoord = aMode8 ? "float64" : "float32";
    anOfs.Ofs() <<  "ply\n";
    anOfs.Ofs() <<  "format ascii 1.0\n";
    anOfs.Ofs() <<  "comment Generated by MMVVI\n";
    anOfs.Ofs() <<  "element vertex " << aSelectionXYZI.size() << "\n";
    anOfs.Ofs() <<  "property " <<  aSpecCoord  <<" x\n";
    anOfs.Ofs() <<  "property " <<  aSpecCoord  <<" y\n";
    anOfs.Ofs() <<  "property " <<  aSpecCoord  <<" z\n";
    //anOfs.Ofs() <<  "property uchar intensity\n";
    anOfs.Ofs() <<  "property uchar red\n";
    anOfs.Ofs() <<  "property uchar green\n";
    anOfs.Ofs() <<  "property uchar blue\n";
    anOfs.Ofs() <<  "element face 0\n";
    anOfs.Ofs() <<  "end_header\n";


    for (auto& aPt : aSelectionXYZI)
    {
        anOfs.Ofs() << aPt.x() << " " << aPt.y() << " " << aPt.z();
        anOfs.Ofs() << " " << aPt.t() << " " << aPt.t() << " " << aPt.t();
        //anOfs.Ofs() << " " << aPt.t();
        anOfs.Ofs() << "\n";
    }
}


template <typename TYPE>
void cTLSImporter::fillRaster(TYPE(*func)(int, const void*), const void* context, const cLazyRaster<TYPE>& aLazyIm) const
{
    MMVII_INTERNAL_ASSERT_tiny(mVectPtsCol.size() == mVectPtsXYZ.size(), "Error: Compute line/col numbers before fill raster");

    const_cast<cLazyRaster<TYPE>&>(aLazyIm).Fill(
        cPt2di(NbCol(), NbLine()),
        func, context,
        mVectPtsCol, mVectPtsLine, mVectPtsTPD.size()
    );
}

template <typename TYPE>
void cTLSImporter::fillRawRaster(TYPE(*func)(int, const void*), const void* context, std::unique_ptr<cIm2D<TYPE>>& aIm) const
{
    MMVII_INTERNAL_ASSERT_tiny(mVectPtsCol.size()==mVectPtsXYZ.size(), "Error: Compute line/col numbers before fill raster");
    aIm.reset(new cIm2D<TYPE>(cPt2di(NbCol(), NbLine()), 0, eModeInitImage::eMIA_Null));
    auto & aRasterData = aIm->DIm();
    for (size_t i=0; i<mVectPtsTPD.size(); ++i)
    {
        cPt2di aPcl = {mVectPtsCol[i], mVectPtsLine[i]};
        aRasterData.SetV(aPcl, func(i, context));
    }
}

// explicit instanciation
template void cTLSImporter::fillRaster<tREAL4>(tREAL4(*func)(int, const void*), const void* context, const cLazyRaster<tREAL4>&) const;
template void cTLSImporter::fillRaster<tU_INT1>(tU_INT1(*func)(int, const void*), const void* context, const cLazyRaster<tU_INT1>&) const;
template void cTLSImporter::fillRawRaster<tREAL4>(tREAL4(*func)(int, const void*), const void* context, std::unique_ptr<cIm2D<tREAL4>>&) const;
template void cTLSImporter::fillRawRaster<tU_INT1>(tU_INT1(*func)(int, const void*), const void* context, std::unique_ptr<cIm2D<tU_INT1>>&) const;

std::string cTLS::RasterIntensityPath(const std::string & aImName)
{
    return aImName + "_intensity.tif";
}

std::string cTLS::RasterIntensityPath(const cPhotogrammetricProject & aPhProj, const std::string & aImIDName)
{
    return RasterIntensityPath(aPhProj.DirTLSRasters()+cTLS::NameFromId(aImIDName, false));
}

void cTLS::FillRasters(const cTLSImporter & aSL_importer)
{
    aSL_importer.fillRaster<tU_INT1>(
        [](int i, const void* ctx)  -> tU_INT1 {
            auto& importer = *static_cast<const cTLSImporter*>(ctx);
            auto aPtAng = importer.mVectPtsTPD[i];
            return (aPtAng.z() < importer.DistMinToExist()) ? 0 : 255;
        },
        &aSL_importer,
        mRasterMask
    );

    if (aSL_importer.HasIntensity()) {
        aSL_importer.fillRaster<tU_INT1>(
            [](int i, const void* ctx)  -> tU_INT1 {
                auto& importer = *static_cast<const cTLSImporter*>(ctx);
                return importer.mVectPtsIntens[i] * 255;
            },
            &aSL_importer,
            mRasterIntensity
        );
    }

    aSL_importer.fillRaster<tREAL4>(
        [](int i, const void* ctx) {
            auto& importer = *static_cast<const cTLSImporter*>(ctx);
            return importer.mVectPtsTPD[i].z();
        },
        &aSL_importer,
        mRasterDistance
    );

    aSL_importer.fillRaster<tREAL4>(
        [](int i, const void* ctx) {
            auto& importer = *static_cast<const cTLSImporter*>(ctx);
            return importer.mVectPtsTPD[i].x();
        },
        &aSL_importer,
        mRasterTheta
        );
    aSL_importer.fillRaster<tREAL4>(
        [](int i, const void* ctx) {
            auto& importer = *static_cast<const cTLSImporter*>(ctx);
            return importer.mVectPtsTPD[i].y();
        },
        &aSL_importer,
        mRasterPhi
        );

#ifdef EXPORT_RASTER_XYZ

    aSL_importer.fillRaster<tREAL4>(
        [](int i, const void* ctx) {
            auto& importer = *static_cast<const cTLSImporter*>(ctx);
            return importer.mVectPtsXYZ[i].x();
        },
        &aSL_importer,
        mRasterX
        );
    aSL_importer.fillRaster<tREAL4>(
        [](int i, const void* ctx) {
            auto& importer = *static_cast<const cTLSImporter*>(ctx);
            return importer.mVectPtsXYZ[i].y();
        },
        &aSL_importer,
        mRasterY
        );
    aSL_importer.fillRaster<tREAL4>(
        [](int i, const void* ctx) {
            auto& importer = *static_cast<const cTLSImporter*>(ctx);
            return importer.mVectPtsXYZ[i].z();
        },
        &aSL_importer,
        mRasterZ
        );
#endif

    mRasterScore.reset(new cIm2D<tREAL4>(cPt2di(aSL_importer.NbCol()+1, aSL_importer.NbLine()+1), 0, eModeInitImage::eMIA_Null));
}

void cTLS::SaveRasters(const cTLSImporter & aSL_importer, const std::string &aPhProjDirOut)
{
    mRasterDistancePath = NameImage() + "_distance.tif";
    if (aSL_importer.HasIntensity())
        mRasterIntensityPath = RasterIntensityPath(NameImage());
    else
        mRasterIntensityPath = "";
    mRasterMaskPath = NameImage() + "_mask.tif";
    mRasterThetaPath = NameImage() + "_Theta.tif";
    mRasterPhiPath = NameImage() + "_Phi.tif";
    // do not save intensity raster, it should have been done before, before decimation
    mRasterDistance.GetRawImage().DIm().ToFile(aPhProjDirOut + NameImage() + "_distance.tif");
    mRasterMask.GetRawImage().DIm().ToFile(aPhProjDirOut + NameImage() + "_mask.tif");
    mRasterTheta.GetRawImage().DIm().ToFile(aPhProjDirOut + NameImage() + "_Theta.tif");
    mRasterPhi.GetRawImage().DIm().ToFile(aPhProjDirOut + NameImage() + "_Phi.tif");

#ifdef EXPORT_RASTER_XYZ
    mRasterXPath = NameImage() + "_X.tif";
    mRasterYPath = NameImage() + "_Y.tif";
    mRasterZPath = NameImage()+ "_Z.tif";
    mRasterX.GetRawImage().DIm().ToFile(aPhProjDirOut + NameImage() + "_X.tif");
    mRasterY.GetRawImage().DIm().ToFile(aPhProjDirOut + NameImage() + "_Y.tif");
    mRasterZ.GetRawImage().DIm().ToFile(aPhProjDirOut + NameImage() + "_Z.tif");
#endif
}

std::string cTLS::IdFromStationAndScan(const std::string & aStationName,const std::string & aScanName)
{
    return aStationName + "-" + aScanName + GetIdSuffix();
}

std::string cTLS::NameFromId(const std::string &aIdName, bool getOriName)
{
    if (!IsNameTLS(aIdName))
        return MMVII_NONE;
    //MMVII_INTERNAL_ASSERT_User(ends_with(aIdName,GetIdSuffix()),eTyUEr::eBadFileRelName,"Error, Scan Id image must end in "+GetIdSuffix());
    std::string aNameImage = aIdName;
    if (getOriName)
        return NameOri_From_PrefixAndImage(PrefixName(),aNameImage);
    else
        return aNameImage;
}

std::string cTLS::AllScansRegexFromStation(const std::string &aIdName, const cPhotogrammetricProject & aPhProj)
{
    auto aTLSOriFile = aPhProj.DirTLSRasters() +  cTLS::NameFromId(aIdName,true);
    auto aLidar = cTLS::FromFile(aTLSOriFile, aPhProj.DirTLSRasters(), false);
    std::string aStationName = aLidar->mStationName;
    delete aLidar;
    return IdFromStationAndScan(aStationName, ".*");
}

bool cTLS::IsNameTLS(const std::string &aImageName)
{
    return ends_with(aImageName,GetIdSuffix());
}

cCalculator<double> * cTLS::CreateEqColinearity(bool WithDerives, int aSzBuf, bool ReUse)
{
    return EqTLS_GCP(WithDerives,aSzBuf,ReUse);
}

cCalculator<double> * cTLS::CreateEqColinearityDist(bool WithDerives, int aSzBuf, bool ReUse)
{
    return EqTLS_GCPD(WithDerives,aSzBuf,ReUse);
}

cCalculator<double> * cTLS::GetEqColinearityDist()
{
    if (!mEqDistColinearityDist)
        mEqDistColinearityDist  = CreateEqColinearityDist(true,10,true);
    return mEqDistColinearityDist;
}

void cTLS::cTLS::PushOwnObsColinearity(std::vector<double> & aVObs, const cPt3dr &)
{
    aVObs.push_back(InternalCalib()->F());
    aVObs.push_back(InternalCalib()->PP().x());
    aVObs.push_back(InternalCalib()->PP().y());
    mPose_WU.PushObs(aVObs,true);
}


void cTLS::cTLS::PushOwnObsColinearityDistance(std::vector<double> & aVObs, tREAL4 aMesDistance)
{
    aVObs.push_back(aMesDistance);
    PushOwnObsColinearity(aVObs,{});
}

void cTLS::FilterIntensity(const cTLSImporter &aSL_importer, tREAL8 aLowest, tREAL8 aHighest)
{
    if (!aSL_importer.HasIntensity())
        return;
    MMVII_INTERNAL_ASSERT_tiny(mRasterMask.isReady(), "Error: mRasterMask must be computed first");
    auto & aMaskImData = GetRasterMask();
    auto & aRasterScoreData = mRasterScore->DIm();
    tREAL8 aMiddle = (aLowest + aHighest) / 2.;
    for (size_t i=0; i<aSL_importer.mVectPtsTPD.size(); ++i)
    {
        cPt2di aPcl = {aSL_importer.mVectPtsCol[i], aSL_importer.mVectPtsLine[i]};
        if ((aSL_importer.mVectPtsIntens[i]<aLowest) || (aSL_importer.mVectPtsIntens[i]>aHighest))
            aMaskImData.SetV(aPcl, 0);
        aRasterScoreData.SetV(aPcl, aRasterScoreData.GetV(aPcl) + fabs(aSL_importer.mVectPtsIntens[i]-aMiddle));
    }
    //aMaskImData.ToFile("MaskIntens.png");
}

void cTLS::FilterIncidence(const cTLSImporter &aSL_importer, tREAL8 aAngMax)
{
    MMVII_INTERNAL_ASSERT_tiny(mRasterMask.isReady(), "Error: mRasterMask must be computed first");
    auto & aMaskImData = GetRasterMask();
    auto & aRasterScoreData = mRasterScore->DIm();

    // TODO: use im.InitCste()
    cIm2D<tREAL4> aImDistGrX(cPt2di(aSL_importer.NbCol()+1, aSL_importer.NbLine()+1), 0, eModeInitImage::eMIA_Null);
    auto & aImDistGrXData = aImDistGrX.DIm();
    cIm2D<tREAL4> aImDistGrY(cPt2di(aSL_importer.NbCol()+1, aSL_importer.NbLine()+1), 0, eModeInitImage::eMIA_Null);
    auto & aImDistGrYData = aImDistGrY.DIm();

    tREAL4 aTanAngMax = tan(aAngMax);

    // gaussian blur of masked image: blur image and mask, for valid pixels, result = blured_im/blured_mask
    auto aRasterDistGauss = mRasterDistance.GetRawImage().Dup();
    auto & aRasterDistGaussData = aRasterDistGauss.DIm();
    ExpFilterOfStdDev(aRasterDistGaussData, 2, 2.);

    //GetRasterMask().ToFile("Mask.tif");
    auto aRasterMaskGauss = Convert((float*)nullptr, GetRasterMask()) * (1./255.);
    auto & aRasterMaskGaussData = aRasterMaskGauss.DIm();
    ExpFilterOfStdDev(aRasterMaskGaussData, 2, 2.);

    //aRasterDistGaussData.ToFile("DistGaussData.tif");
    //aRasterMaskGaussData.ToFile("MaskGaussData.tif");

    cImGrad<tREAL4> aDistGradIm(aRasterDistGauss);
    ComputeSobel<tREAL4,tREAL4>(*aDistGradIm.mDGx, *aDistGradIm.mDGy, aRasterDistGaussData);
    for (int l = 0 ; l < aSL_importer.NbLine(); ++l)
    {
        //tREAL4 phi = lToPhiApprox(l, aSL_importer.PhiStart(), aSL_importer.PhiStep());
        tREAL4 phi = InternalCalib()->DirBundle({0.,(double)l}).y();
        tREAL4 aStepThetaFix = aSL_importer.ThetaStep()*cos(phi);
        for (int c = 0 ; c < aSL_importer.NbCol(); ++c)
        {
            cPt2di aPt(c, l);
            tREAL4 aDist = GetRasterDistance().GetV(aPt);
            tREAL4 aValDistGradX = aDistGradIm.Gx(aPt);
            tREAL4 aValDistGradY = aDistGradIm.Gy(aPt);
            tREAL4 aValGaussMask = aRasterMaskGaussData.GetV(aPt);
            tREAL4 aValMask = GetRasterMask().GetV(aPt);
            if (! aValMask)
                continue;
            tREAL4 aTanIncidX = aValDistGradX / (aStepThetaFix * aDist) / aValGaussMask;
            aImDistGrXData.SetV(aPt, aTanIncidX);
            tREAL4 aTanIncidY = aValDistGradY / (aSL_importer.PhiStep() * aDist) / aValGaussMask;
            aImDistGrYData.SetV(aPt, aTanIncidY);
            if (fabs(aTanIncidX*aTanIncidX+aTanIncidY*aTanIncidY)>aTanAngMax*aTanAngMax)
                aMaskImData.SetV(aPt, 0);
            aRasterScoreData.SetV(aPt, aRasterScoreData.GetV(aPt) + 10.*fabs(aTanIncidX*aTanIncidX+aTanIncidY*aTanIncidY));
        }
    }
    //aImDistGrXData.ToFile("DistGrXData.tif");
    //aImDistGrYData.ToFile("DistGrYData.tif");
    //aMaskImData.ToFile("MaskIncidence.png");
}

void cTLS::FilterDistance(tREAL8 aDistMin, tREAL8 aDistMax)
{
    MMVII_INTERNAL_ASSERT_tiny(mRasterMask.isReady(), "Error: mRasterMask must be computed first");
    auto & aMaskImData = GetRasterMask();
    //auto & aRasterScoreData = mRasterScore->DIm(); // add something to mRasterScore?
    auto & aRasterDistData = GetRasterDistance();
    for (int l = 0 ; l < SzPix().y(); ++l)
    {
        for (int c = 0 ; c < SzPix().x(); ++c)
        {
            cPt2di aPt(c, l);
            tREAL4 aDist = aRasterDistData.GetV(aPt);
            if ((aDist<aDistMin)||(aDist>aDistMax))
            {
                aMaskImData.SetV(aPt, 0);
            }
        }
    }
}

void cTLS::MaskBuffer(const cTLSImporter &aSL_importer, tREAL8 aAngBuffer, const std::string &aPhProjDirOut)
{
    if (aAngBuffer==0)
        return;
    StdOut() << "Computing Mask buffer..."<<std::endl;
    MMVII_INTERNAL_ASSERT_tiny(mRasterMask.isReady(), "Error: mRasterMask must be computed first");
    auto & aMaskImData = GetRasterMask();
    mRasterMaskBuffer.reset( new cIm2D<tU_INT1>(cPt2di(aSL_importer.NbCol(), aSL_importer.NbLine()), 0, eModeInitImage::eMIA_NoInit));
    auto & aMaskBufImData = mRasterMaskBuffer->DIm();

    auto & aRasterScoreData = mRasterScore->DIm();

    bool aHzLoop = false;
    if (fabs(fabs(aSL_importer.ThetaStep()) * (aSL_importer.NbCol()+1) - 2 * M_PI) < 2 * fabs(aSL_importer.ThetaStep()))
        aHzLoop = true;

    tREAL8 aRadPx = aAngBuffer/aSL_importer.PhiStep();
    aMaskBufImData.InitCste(255);

    std::vector<bool> aLinesFull(aSL_importer.NbLine()+1, false); // record lignes completely masked to pass them next time
    for (int l = 0 ; l < aSL_importer.NbLine(); ++l)
    {
        for (int c = 0 ; c < aSL_importer.NbCol(); ++c)
        {
            auto aMaskVal = aMaskImData.GetV(cPt2di(c, l));
            if (aMaskVal==0)
            {
                for (int il = l - aRadPx; il <= l + aRadPx; ++il)
                {
                    if ((il<0) || (il>=aSL_importer.NbLine())) continue;
                    if (aLinesFull[il]) continue;
                    //tREAL8 phi = InternalCalib()->DirBundle({0.,(double)l}).y();
                    tREAL8 w = fabs(sqrt(aRadPx*aRadPx - (il-l)*(il-l)) ); // is  /cos(phi)); useful?
                    if (w>aSL_importer.NbCol())
                    {
                        w=aSL_importer.NbCol();
                        aLinesFull[il] = true;
                        // TODO: fill line and continue
                    }
                    for (int ic = c - w; ic <= c + w; ++ic)
                    {
                        int icc = ic; // working copy
                        if (aHzLoop)
                        {
                            if (icc<0)
                                icc += (aSL_importer.NbCol()+1);
                            if (icc>aSL_importer.NbCol())
                                icc -= (aSL_importer.NbCol()+1);
                        }
                        if ((icc<0)||(icc>=aSL_importer.NbCol()))
                            continue;
                        aMaskBufImData.SetV(cPt2di(icc, il), 0);
                    }
                }
            }
        }
    }
    for (int l = 0 ; l < aSL_importer.NbLine(); ++l)
        for (int c = 0 ; c < aSL_importer.NbCol(); ++c)
        {
            if (aMaskBufImData.GetV(cPt2di(c, l))==0)
            {
                aRasterScoreData.SetV(cPt2di(c, l), 1000.);
                aMaskImData.SetV(cPt2di(c, l), 0);
            }
        }
}

void cTLS::SelectPatchCenters1(int aNbPatches)
{
    mPatchCenters.clear();
    float aNbPatchesFactor = 2.; // a priori search for aNbPatches * aNbPatchesFactor
    auto & aRasterScoreData = mRasterScore->DIm();
    cResultExtremum aRes;
    double aRadius = sqrt(aRasterScoreData.SzX()*aRasterScoreData.SzY()/(M_PI*aNbPatches))/aNbPatchesFactor;
    ExtractExtremum1(aRasterScoreData, aRes, aRadius);
    mPatchCenters = aRes.mPtsMin;
    StdOut() << "Nb patches: " << mPatchCenters.size() <<"\n";
    //std::fstream file1;
    //file1.open("centers.txt", std::ios_base::out);
    //for (auto & aCenter : mPatchCenters)
    //    file1 << aCenter.x() << " " << -aCenter.y() <<"\n";
    //aRasterScoreData.ToFile("Score.tif");
}

void cTLS::SelectPatchCenters2(int aNbPatches, cDataIm2D<tU_INT1> * aSupMaskDIm)
{
    if (aSupMaskDIm)
        MMVII_INTERNAL_ASSERT_tiny(
            aSupMaskDIm->Sz() == InternalCalib()->SzPix(),
            "Error: Sup mask must have the same size as TLS mask");
    mPatchCenters.clear();
    auto & aRasterMaskData = GetRasterMask();
    /*cResultExtremum aRes;
    double aRadius = sqrt(aRasterMaskBufferData.SzX()*aRasterMaskBufferData.SzY()/(M_PI*nbPatches));
    ExtractExtremum1(aRasterMaskBufferData, aRes, aRadius);
    mPatchCenters = aRes.mPtsMax;*/

    // regular grid
    auto [aAvgDist, aNbValid, aNbNotMasked] = AvgDistNbValidAndNbNotMasked();
    MMVII_INTERNAL_ASSERT_tiny(
        aNbNotMasked>0,
        "Error: all the scan is masked!");

    auto & aRasterDistData = GetRasterDistance();
    aNbPatches = aNbPatches * sqrt(2); // ??
    float aXYratio=((float)aRasterMaskData.SzX())/aRasterMaskData.SzY();
    int aNbPatchesX = sqrt((double)aNbPatches)*sqrt(aXYratio)+1;
    int aNbPatchesY = sqrt((double)aNbPatches)/sqrt(aXYratio)+1;
    float aNbPatchesFactor = // a priori search for aNbPatches * aNbPatchesFactor, to adjust for no return
        sqrt(PixelDomain().Sz().x()*PixelDomain().Sz().y()/ ((aNbValid+aNbNotMasked)/2.));
    float aX;
    float aY = float(aRasterMaskData.SzY()) / aNbPatchesY / 3.;
    float aYmax = PixelDomain().Sz().y() - aY - 1;
    float aXStep;
    float aYStep = float(aRasterMaskData.SzY()) / aNbPatchesY / aNbPatchesFactor;
    if (aYStep<1.)
        aYStep = 1.;
    int aLineCounter = 0;
    float aXdecal = float(aRasterMaskData.SzX()) / aNbPatchesX;

    std::cout<<"aAvgDist="<<aAvgDist<<" aNbValid="<<aNbValid<<
               " aNbPatchesFactor="<<aNbPatchesFactor<<" aYStep="<<aYStep<<"\n";
    while (aY<aYmax)
    {
        aX = aXdecal * ((aLineCounter%2)?1./3.:2./3.);
        auto aPhi = (aY - InternalCalib()->PP().y()) / InternalCalib()->F();
        float aYStepCurr = aYStep;
        double aLineAvgDist = 0;
        int aLineNbPts = 0;
        while (aX<aRasterMaskData.SzX()-aXdecal*1./3.)
        {
            // take lat/long proj into account
            aXStep = fabs(((float)aRasterMaskData.SzX()) / aNbPatchesX / aNbPatchesFactor / cos(aPhi))+1;
            auto aPt = cPt2di(aX, aY);
            if (aRasterMaskData.GetV(aPt) && ( (!aSupMaskDIm) || aSupMaskDIm->GetV(aPt)))
            {
                mPatchCenters.push_back(aPt);
                auto aDist = aRasterDistData.GetV(aPt);
                aXStep *= aAvgDist/aDist; // take depth into account
                aLineAvgDist += aDist;//*aDist;
                aLineNbPts++;
            } else
                aXStep /= 9.; // if this pixel has no response, search next closer than normal step
            if (aXStep<2.)
                aXStep = 2.;
            aX += aXStep;
        }
        if (aLineNbPts>0)
            aYStepCurr *= aAvgDist/(aLineAvgDist/aLineNbPts);

        aY += aYStepCurr;
        aLineCounter++;
    }

    StdOut() << "Nb patches: " << mPatchCenters.size() <<"\n";
    //std::fstream file1;
    //file1.open("centers.txt", std::ios_base::out);
    //for (auto & aCenter : mPatchCenters)
    //    file1 << aCenter.x() << " " << -aCenter.y() <<"\n";
}

// set a regular grid, subdivide parts if deep, keep best score in cell
void cTLS::SelectPatchCenters3(int aNbPatches, cDataIm2D<tU_INT1> * aSupMaskDIm, cPt2di aOffset)
{
    if (aSupMaskDIm)
        MMVII_INTERNAL_ASSERT_strong(
            aSupMaskDIm->Sz() == InternalCalib()->SzPix(),
            "Error: Sup mask must have the same size as TLS mask");

    //auto [aAvgDist, aNbValid, aNbNotMasked] = AvgDistNbValidAndNbNotMasked();
    //std::cout<<"aAvgDist="<<aAvgDist<<" aNbValid="<<aNbValid<<
    //    " aNbNotMasked="<<aNbNotMasked<<"\n";

    auto & aRasterMaskData = GetRasterMask();
    auto & aRasterDistData = GetRasterDistance();

    // increase the number of cells to correspond to empty areas
    float aNbPatchesFactor = 1.1;//sqrt((aRasterDistData.SzX()*aRasterDistData.SzY())/(float(aNbNotMasked+1)));

    //fix dist image : d <= d*cos(aPhi)
    cIm2D<tREAL4> aImDistFix(aRasterDistData.Sz(),0,eModeInitImage::eMIA_Null);
    auto & aImDistFixData = aImDistFix.DIm();
    for (int l = 0 ; l < aRasterDistData.Sz().y(); ++l)
    {
        tREAL4 aPhi = InternalCalib()->DirBundle({0.,(double)l}).y();
        for (int c = 0 ; c <aRasterDistData.Sz().x(); ++c)
        {
            aImDistFixData.GetLine(l)[c] = aRasterDistData.GetLine(l)[c]*aRasterMaskData.GetLine(l)[c]*cos(aPhi);
        }
    }
    mPatchCenters.clear();

    cQuadTree aQuadTree(&aImDistFixData);
    aQuadTree.Split(aNbPatches*aNbPatchesFactor, aOffset);

    std::cout<<"QuadTree: "<<aQuadTree.GetCurNbCell()<<"\n";

    // make patches, good points on each leafs
    for (auto& aLeaf: aQuadTree.GetVLeafs())
    {
        auto aLeafCenter = (aLeaf->GetArea().P0() + aLeaf->GetArea().P1())/2;
        cPt2di aBestPt = aLeafCenter;
        float aBestScore = 0;
        for (auto &aPx: aLeaf->GetArea()) // very long if big leafs...
        {
            float aCurScore = aRasterMaskData.GetV(aPx) * aRasterDistData.GetV(aPx) / (1. + Norm2(aPx-aLeafCenter));
            if (aSupMaskDIm)
                aCurScore *= aSupMaskDIm->GetV(aPx);
            if (aCurScore > aBestScore)
            {
                aBestScore = aCurScore;
                aBestPt = aPx;
            }
        }
        if (aBestScore>0)
            mPatchCenters.push_back(aBestPt);
    }
    StdOut() << "Nb patches: " << mPatchCenters.size() <<"\n";
}

void cTLS::MakeVisu(const cPhotogrammetricProject & aPhProj) const
{
    auto & aRasterDistData = GetRasterDistance();
    double aDistMax = 0.;
    int aPtSize = 1 + aRasterDistData.SzX()/1000;

    for (auto & aPt :  aRasterDistData)
    {
        if (aRasterDistData.GetV(aPt)>aDistMax)
            aDistMax=aRasterDistData.GetV(aPt);
    }
    cRGBImage  aImDist8b =
        (GetRasterIntensity()&&(GetRasterIntensity()->Sz()==GetRasterDistance().Sz()))?
                RGBImFromGray(*GetRasterIntensity(), 1., 1.) :
                RGBImFromGray(aRasterDistData, 255./aDistMax,1);
    for (auto & aCenter : mPatchCenters)
    {
        //aImDist8b.SetRGBPoint(ToR(aCenter)-cPt2dr(0.,0.), cRGBImage::Red);
        //aImDist8b.RawSetPoint(aCenter, cRGBImage::Red);
        aImDist8b.FillRectangle(cRGBImage::Red, aCenter-cPt2di(aPtSize,aPtSize), aCenter+cPt2di(aPtSize,aPtSize), {0.,0.,0.});
    }
    std::string aPath = aPhProj.DirVisuAppli() + mStationName + "_" + mScanName + "_patches.png";
    aImDist8b.ToFile(aPath);

}

bool cTLS::isInsideNormalInterpolator(cPt2dr & aPt) const
{
    const auto [aSz,aInterp] = getNormalInterpolator( aPt );
    return GetRasterDistance().InsideInterpolator(*aInterp,aPt,1.0);
}

/**
 * Fill std::list<cLidarRasterPatch> &aLPatches
 *
 * for scan to image patches, computes the list of used points for each patch, given the median distance to images
 */
void cTLS::MakePatches
    (std::list<cTLSPatch> &aLPatches,
     const std::vector<cSensorCamPC *> & aVCam,
     int    aNbPointByPatch,
     int    aSzMin,
     float  aFactor
     ) const
{
    //StdOut() << "MakePatches\n";
    auto & aRasterDistData = GetRasterDistance();
    auto & aRasterMaskData = GetRasterMask();

    //#define NUMMAKEPATCHDEBUG 1000

    // shortcut if only 1 point needed: just get the centers
    if (aNbPointByPatch==1)
    {
        for (size_t i=0; i<mPatchCenters.size(); ++i)
        {
            auto & aCenter = mPatchCenters[i];
            MMVII_INTERNAL_ASSERT_tiny(IsMaskedPoint(ToR(aCenter))==false, "Error: patch " + ToStr(aCenter) + " is on a masked area");
            auto aCenterR = ToR(aCenter);
            if (isInsideNormalInterpolator(aCenterR))  // is it sufficiently inside
            {
                // normal from grad
                //auto aN = Image2NormalInstr1Pt(aCenterR);
                //aLPatches.push_back({i, {aCenter}, {}, aN});

                // normal from plan
                const auto [aSz,aInterpN] = getNormalInterpolator(ToR(aCenter));
                auto aBBox = cPixBox<2>::BoxWindow(aCenter, aSz/2);
                auto [aD,aS,aNormalGnd,aGr] = getDistSigmaNormalPlanGrad(ToR(aCenter),aBBox);
                if (!aNormalGnd.IsValid()) //test all results
                    continue;
                auto aNinstr = Pose().Rot().Inverse(aNormalGnd);
                aLPatches.push_back({i, {aCenter}, {}, aNinstr});
                //std::cout<<"make patch "<<aSz<<" "<<aCenter<<" N="<<aN<<" or "<<aNinstr<<"\n";
            }
        }
    #ifdef NUMMAKEPATCHDEBUG
        StdOut() << "1 pt patchs: "<<aLPatches.size()<<"\n";
    #endif
        return;
    }

    #ifdef NUMMAKEPATCHDEBUG
    StdOut() << "Make patch debug\n";
    #endif
    std::vector<tREAL8> aVectGndPixelSize;
    aVectGndPixelSize.resize(aVCam.size());
    // parse center points
    for (size_t i=0; i<mPatchCenters.size(); ++i)
    {
        auto & aCenter = mPatchCenters[i];
        auto aCenterR = ToR(aCenter);
        if (!isInsideNormalInterpolator(aCenterR))  // is it sufficiently inside
            continue;
        //search for average GndPixelSize
        aVectGndPixelSize.clear();
        cPt3dr aGndCenter = Image2Ground(aCenter);
        int aNumCamVisib = 0;
        for (const auto & aCam: aVCam)
        {
            if (dynamic_cast<cTLS*>(aCam))
                continue; // do not try on other scans, and Ground2Image may not work on TLS
            if (aCam->IsVisible(aGndCenter))
            {
                ++aNumCamVisib;
                tREAL8 aDist = Norm2(aCam->Center()-aGndCenter);
                cPt2dr aImCenter = aCam->Ground2Image(aGndCenter);

                aVectGndPixelSize.push_back(Norm2(aCam->ImageAndDepth2Ground(cPt3dr{aImCenter.x(), aImCenter.y(), aDist})
                                                  - aCam->ImageAndDepth2Ground(cPt3dr{aImCenter.x()+1., aImCenter.y(), aDist})));

            }
        }
        if (aNumCamVisib<2)
        {
        #ifdef NUMMAKEPATCHDEBUG
            //if (i<NUMMAKEPATCHDEBUG)
            //    StdOut() << "Not enought obs: " << aNumCamVisib << "\n";
        #endif
            continue;
        }
        tREAL8 aGndPixelSize = NonConstMediane(aVectGndPixelSize);
    #ifdef NUMMAKEPATCHDEBUG
        if (i<NUMMAKEPATCHDEBUG)
            StdOut() << "Patch " << i << ": "<< aCenter << " GndPixelSize: " << aGndPixelSize << "\n";
    #endif
        // compute raster step to get aNbPointByPatch separated by aGndPixelSize
        tREAL4 aMeanDepth = aRasterDistData.GetV(aCenter);

        cPt3dr aCenterThetaPhiDist = Image2ThetaPhiDist(aCenter);
        //StdOut() << "CenterThetaPhiDist: " << aCenterThetaPhiDist << "\n";
        tREAL4 aThetaStep = NAN;
        if (aCenter.x() < GetRasterDistance().SzX()/2) // TODO: strange way to compute steps?
            aThetaStep = aCenterThetaPhiDist.x() - Image2ThetaPhiDist(aCenter+cPt2di(1, 0)).x();
        else
            aThetaStep = Image2ThetaPhiDist(aCenter-cPt2di(1, 0)).x() - aCenterThetaPhiDist.x();

        tREAL4 aProjColFactor = cos(aCenterThetaPhiDist.y());
        tREAL4 aNbStepRadius = sqrt(aNbPointByPatch+2) / 2.;
        tREAL4 aScanPxGndW = fabs(aThetaStep) * aMeanDepth * aProjColFactor; // TODO: use normale?
        tREAL4 aScanPxGndH = fabs(aThetaStep) * aMeanDepth;
        tREAL4 aRasterStepPixelsY = aFactor * aGndPixelSize / aScanPxGndH;
        tREAL4 aRasterStepPixelsX = aFactor * aGndPixelSize / aScanPxGndW;
    #ifdef NUMMAKEPATCHDEBUG
        if (i<NUMMAKEPATCHDEBUG)
            StdOut() << aLPatches.size() << " RasterStepPixels: " << aRasterStepPixelsX << " " << aRasterStepPixelsY << "\n";
    #endif
        // have a least one scan step of difference between patch points
        if (aRasterStepPixelsX < 1.)
            aRasterStepPixelsX = 1.;
        if (aRasterStepPixelsY < 1.)
            aRasterStepPixelsY = 1.;

        //std::cout<<"Patch TLSdist="<<aMeanDepth<<", aScanPxGndW="<<aScanPxGndW
        //          <<", aScanPxGndH="<<aScanPxGndH<<", aGndPixelSize="<<aGndPixelSize
        //          <<", aRasterStepPixelsX="<<aRasterStepPixelsX<<", aRasterStepPixelsY="<<aRasterStepPixelsY<<"\n";

        std::vector<cPt2di> aPatchPts = {aCenter}; // convention: center is at first
#ifdef NUMMAKEPATCHDEBUG
        if (i<NUMMAKEPATCHDEBUG)
        {
            for (auto const & aPt:aPatchPts)
                std::cout<<aPt<<" ";
            std::cout<<"\n";
        }
#endif
        for (int aJ = -aNbStepRadius; aJ<=aNbStepRadius; ++aJ)
            for (int aI = -aNbStepRadius; aI<=aNbStepRadius; ++aI)
            {
                if ((aI==0)&&(aJ==0))
                    continue; // do not add center twice
                cPt2di aPt = aCenter + cPt2di(aI*aRasterStepPixelsX,aJ*aRasterStepPixelsY);
                if (aRasterMaskData.Inside(aPt) && aRasterMaskData.GetV(aPt))
                    aPatchPts.push_back(aPt);
            }

        // some requirement on minimal size
        if ((int)aPatchPts.size() > aSzMin)
        {
            // normal from grad
            //auto aN = Image2NormalInstr1Pt(aCenterR);
            //aLPatches.push_back({i, aPatchPts, {}, aN});
            // normal from plan
            const auto [aSz,aInterpN] = getNormalInterpolator(aCenterR);
            auto aBBox = cPixBox<2>::BoxWindow(aCenter, aSz/2);
            auto [aD,aS,aNormalGndB,aGr] = getDistSigmaNormalPlanGrad(aCenterR,aBBox);
            if (!aNormalGndB.IsValid()) //test all results
                continue;
            auto aNinstr = Pose().Rot().Inverse(aNormalGndB);
            aLPatches.push_back({i, aPatchPts, {}, aNinstr});

            //std::cout<<"make patch "<<aCenter<<" N="<<aN<<" or "<<aNinstr<<"\n";
        #ifdef NUMMAKEPATCHDEBUG
            if (i<NUMMAKEPATCHDEBUG)
            {
                for (auto const & aPt:aPatchPts)
                    std::cout<<aPt<<" ";
                std::cout<<"\n";
            }
        #endif
        }
    }
#ifdef NUMMAKEPATCHDEBUG
    StdOut() << "multi-pt patchs: "<<aLPatches.size()<<"\n";
#endif
}

cIm2D<tU_INT1> cTLS::projectIntensityFrom(const cTLS& aFrom) const
{
    StdOut() << "Reproject " << aFrom.NameImage() << " on " << NameImage() << "\n";
    cIm2D<tU_INT1> aProj(Sz(),nullptr,eModeInitImage::eMIA_Null);
    if (!aFrom.GetRasterIntensity())
    {
        MMVII_UserError(eTyUEr::eUnClassedError, std::string("Error, no intensity for scan \"") + aFrom.NameImage() + "\": ");
        return aProj;
    }

    auto & aProjDIm = aProj.DIm();
    auto & aFromDIm = *aFrom.GetRasterIntensity();
    for (const auto & aP : aProjDIm)
    {
        auto aPgnd = Image2Ground(aP);
        auto aPfrom = ToI(aFrom.Ground2Image(aPgnd));
        if (aFromDIm.Inside(aPfrom))
            aProjDIm.SetV(aP, aFromDIm.GetV(aPfrom));
    }
    return aProj;
}

template <typename T>
cDataIm2D<T>& cTLS::GetOrLoad(const cLazyRaster<T>& lazyRaster) const
{
    {
        std::shared_lock<std::shared_mutex> lock(lazyRaster.mMutex);
        if (lazyRaster.mRaster) {
            return lazyRaster.mRaster->DIm();
        }
    }

    std::unique_lock<std::shared_mutex> lock(lazyRaster.mMutex);

    if (!lazyRaster.mRaster) {
        StdOut() << "Read raster " << lazyRaster.mPath << "\n";
        lazyRaster.mRaster = std::make_unique<cIm2D<T>>(
            cIm2D<T>::FromFile(mDataDir + "/" + lazyRaster.mPath)
            );
    }

    return lazyRaster.mRaster->DIm();
}

const std::string & cTLS::StationName() const
{
    return mStationName;
}

const std::string & cTLS::ScanName() const
{
    return mScanName;
}

const cDataIm2D<tREAL4>& cTLS::GetRasterDistance() const
{
    return GetOrLoad(mRasterDistance);
}

const cDataIm2D<tU_INT1>& cTLS::GetRasterMask() const
{
    return GetOrLoad(mRasterMask);
}

cDataIm2D<tU_INT1>& cTLS::GetRasterMask()
{
    return GetOrLoad(mRasterMask);
}

const cDataIm2D<tU_INT1>* cTLS::GetRasterIntensity() const
{
    if (mRasterIntensityPath.empty())
        return nullptr;
    return &GetOrLoad(mRasterIntensity);
}

const cDataIm2D<tREAL4>& cTLS::GetRasterTheta() const
{
    return GetOrLoad(mRasterTheta);
}

const cDataIm2D<tREAL4>& cTLS::GetRasterPhi() const
{
    return GetOrLoad(mRasterPhi);
}

#ifdef EXPORT_RASTER_XYZ
const cDataIm2D<tREAL4>& cTLS::GetRasterX() const
{
    return GetOrLoad(mRasterX);
}

const cDataIm2D<tREAL4>& cTLS::GetRasterY() const
{
    return GetOrLoad(mRasterY);
}

const cDataIm2D<tREAL4>& cTLS::GetRasterZ() const
{
    return GetOrLoad(mRasterZ);
}
#endif

void cTLS::ForgetRasters()
{
    mRasterDistance.Forget();
    mRasterIntensity.Forget();
    mRasterMask.Forget();
    mRasterTheta.Forget();
    mRasterPhi.Forget();

#ifdef EXPORT_RASTER_XYZ
    mRasterX.Forget();
    mRasterY.Forget();
    mRasterZ.Forget();
#endif
}

void cTLS::AddData(const  cAuxAr2007 & anAux)
{
    cSensorCamPC::AddData(anAux);
    MMVII::AddData(cAuxAr2007("StationName",anAux),mStationName);
    MMVII::AddData(cAuxAr2007("ScanName",anAux),mScanName);

    MMVII::AddData(cAuxAr2007("RasterDistance",anAux),mRasterDistancePath);
    MMVII::AddData(cAuxAr2007("RasterIntensity",anAux),mRasterIntensityPath);
    MMVII::AddData(cAuxAr2007("RasterMask",anAux),mRasterMaskPath);
    MMVII::AddData(cAuxAr2007("RasterTheta",anAux),mRasterThetaPath);
    MMVII::AddData(cAuxAr2007("RasterPhi",anAux),mRasterPhiPath);
#ifdef EXPORT_RASTER_XYZ
    MMVII::AddData(cAuxAr2007("RasterX",anAux),mRasterXPath);
    MMVII::AddData(cAuxAr2007("RasterY",anAux),mRasterYPath);
    MMVII::AddData(cAuxAr2007("RasterZ",anAux),mRasterZPath);
#endif
    //MMVII::AddData(cAuxAr2007("RasterTheta",anAux),mRasterThetaPath);
    //MMVII::AddData(cAuxAr2007("RasterPhi",anAux),mRasterPhiPath);
    //MMVII::AddData(cAuxAr2007("RasterThetaErr",anAux),mRasterThetaErrPath);
    //MMVII::AddData(cAuxAr2007("RasterPhiErr",anAux),mRasterPhiErrPath);
    MMVII::AddData(cAuxAr2007("Sigma",anAux),mSigma);

    MMVII::AddData(cAuxAr2007("RotInput2Raster",anAux),mRotInput2Raster);

    MMVII::AddData(cAuxAr2007("PatchCenters",anAux),mPatchCenters);
}

void AddData(const  cAuxAr2007 & anAux,cTLS & aSL)
{
   aSL.AddData(anAux);
}


template<typename TYPE>
void TestRaster2Gnd2Raster(const std::vector<TYPE> &aVectPtsTest, cTLS * aScan)
{
    float aPrecision = 1e-2;
    if constexpr (std::is_same_v<TYPE, cPt2di>)
        aPrecision = 1e-3;
    long i=0;
    for (auto & aPIm: aVectPtsTest)
    {
        //std::cout<<"Test " << i << ": "<<aPIm<<"\n";
        auto aPgnd = aScan->Image2Ground(aPIm);
        auto aPImtest = aScan->Ground2Image(aPgnd);
        //std::cout<<"Result: "<<aPIm<<" -> "<<aPgnd<<" -> "<<aPImtest<<"\n";
        ++i;
        MMVII_INTERNAL_ASSERT_bench(Norm2(ToR(aPIm)-aPImtest)<aPrecision ,"TestRaster2Gnd2Raster: " + std::to_string(i));
    }
}

/// tests the scans of a cube, where summit is {8.66,0,0} in ground coords
void TestPose(const std::string & aInPath, const std::string & aScanName, const cPt2dr& aSummitPx, bool aTestNormals)
{
    cTLS * aScan =  cTLS::FromFile(aInPath + aScanName, aInPath, false);
    auto aRasterPx = aScan->Ground2Image({8.66,0,0});
    //std::cout<<"Result: "<<aRasterPx<<" - theoritical "<<aSummitPx<<" -> error "<<Norm2(aRasterPx-aSummitPx)<<"\n";
    MMVII_INTERNAL_ASSERT_bench(Norm2(aRasterPx-aSummitPx)<1e-3 ,"TestPose " + aScanName);

    if (aTestNormals)
    {
        // the 3 points on left, right bottom should correspond to cube faces, with simple ground normals extracted from blender's matrix_world
        static const std::vector<std::pair<cPt2di, cPt3dr>> aVNormals
          { {{10,40},{-0.5792279839515686, -0.7071067094802856, -0.40557974576950073} },  // top left
            {{90,40},{-0.5792279839515686,  0.7071067094802856, -0.40557974576950073} }, // top right
            {{50,90}, {-0.5735763907432556, 0, 0.8191520571708679}} }; // bottom
        std::unique_ptr<cDiffInterpolator1D> aInterp(cDiffInterpolator1D::AllocFromNames({"Linear"}));

        //std::cout<<aScanName<<"\n";
        for (const auto& [aTestPt, aTestNgnd]: aVNormals)
        {
            // get dist, normal vector and grad from plan estim
            auto aBBox = cPixBox<2>::BoxWindow(aTestPt, 5);
            auto [aD,aS,aNgnd,aGr] = aScan->getDistSigmaNormalPlanGrad(ToR(aTestPt),aBBox);

            cPt3dr aNormalIntr1Pt = aScan->Image2NormalInstr1Pt(ToR(aTestPt));
            cPt3dr aNormalGnd1Pt = aScan->Pose().Rot().Value(aNormalIntr1Pt);

            // compare with direct val ang grad with interpolator
            auto [aDist, aDistGr] = aScan->GetRasterDistance().GetValueAndGradInterpol(*aInterp,ToR(aTestPt));
            //std::cout<<"    Dplan="<<aD<<" Dinterpol="<<aDist
            //         <<"\n    Ntest="<<aTestNgnd<<" Nplan="<<aNgnd<<" N1Pt="<<aNormalGnd1Pt
            //         <<"\n    GrPlan="<<aGr<< " GrInterpol="<<aDistGr<<"\n";

            MMVII_INTERNAL_ASSERT_bench(fabs(aD-aDist)<1e-3 ,"TestPose " + aScanName + " D");
            MMVII_INTERNAL_ASSERT_bench(Norm2(aTestNgnd-aNgnd)<1e-3 ,"TestPose " + aScanName + " N");
            MMVII_INTERNAL_ASSERT_bench(Norm2(aTestNgnd-aNormalGnd1Pt)<1e-2 ,"TestPose " + aScanName + " N1Pt"); // not very precise
            MMVII_INTERNAL_ASSERT_bench(Norm2(aGr-aDistGr)<1e-3 ,"TestPose " + aScanName + " Gr");
        }

    }
    delete aScan;
}

void BenchTLS(cParamExeBench & aParam)
{
    if (! aParam.NewBench("TLS")) return;

    const std::string & aInPath = cMMVII_Appli::CurrentAppli().InputDirTestMMVII() + "/TLS/Ex1/";

    // test with scan pose = Id
    cTLS * aScan =  cTLS::FromFile(aInPath + "Ori-TLS-St1-Sc1.tsl.gif.xml", aInPath, false);
    //aScan->ToPly(cMMVII_Appli::CurrentAppli().TmpDirTestMMVII() + "/TLS.ply");

    cPt2di aCenter = aScan->Sz()/2;
    auto & sz = aScan->InternalCalib()->SzPix();
    std::vector<cPt2di> aVectPtsTest1 = {aCenter, {1, aCenter.y()}, {sz.x()-2, aCenter.y()}, {1, 1}, {sz.x()-2, sz.y()-2}};
    TestRaster2Gnd2Raster(aVectPtsTest1, aScan);

    std::vector<cPt2dr> aVectPtsTest2;
    for (int i = 0; i<10; ++i)
        aVectPtsTest2.push_back( ToR(aCenter) + cPt2dr(aCenter.x()/10. * i * cos(2*M_PI*i/10),
                                            aCenter.y()/10. * i * sin(2*M_PI*i/10)));
    TestRaster2Gnd2Raster(aVectPtsTest2, aScan);

    // set a bad F, to make Ground2ImagePrecise different from simple projection
    tREAL8 aOriginalF = aScan->InternalCalib()->MapPProj2Im().F();
    aScan->InternalCalib()->MapPProj2Im().F()*=0.9;
    // TestRaster2Gnd2Raster(aVectPtsTest1, aScan); // TODO: what to do with points out of raster?
    TestRaster2Gnd2Raster(aVectPtsTest2, aScan);
    // restore original For next iteration
    aScan->InternalCalib()->MapPProj2Im().F() = aOriginalF;

    delete aScan;

    // tests with scan Id
    TestPose(aInPath, "Ori-TLS-St1-Sc1.tsl.gif.xml", {50,50}, true);

    // tests with scan translation
    TestPose(aInPath, "Ori-TLS-St2-Sc1.tsl.gif.xml", {35.5508,50}, true);

    // tests with scan translation + rotation
    TestPose(aInPath, "Ori-TLS-St3-Sc1.tsl.gif.xml", {40.7816,64.542}, false);

    // just rot x
    TestPose(aInPath, "Ori-TLS-St4-Sc1.tsl.gif.xml", {66.91194,60.72881}, true);

    // just rot xyz
    TestPose(aInPath, "Ori-TLS-St5-Sc1.tsl.gif.xml", {67.6836,71.4344}, true);

    //std::cout<<"Bench TLS finished."<<std::endl;
    aParam.EndBench();
    return;
}


};

