#include "cMMVII_Appli.h"
#include "MMVII_Geom3D.h"
#include "MMVII_Bench.h"

#include <pdal/PointTable.hpp>
#include <pdal/PointView.hpp>
#include <pdal/Options.hpp>
#include <pdal/StageFactory.hpp>
#include <pdal/io/BufferReader.hpp>

/*  Point clouds read with PDAL in cTriangulation3D; PDAL headers are kept in this file only */

namespace MMVII
{

bool IsPdalCloudFile(const std::string & aName)
{
    std::string aPost = LastPostfix(aName);
    return UCaseEqual(aPost,"las") || UCaseEqual(aPost,"laz");
}

template <class Type> void cTriangulation3D<Type>::PdalInit(const std::string & aNameFile)
{
    try
    {
        pdal::StageFactory aFactory;  // owns the stage it creates
        pdal::Stage * aReader = aFactory.createStage(pdal::StageFactory::inferReaderDriver(aNameFile));
        if (aReader == nullptr)
        {
            MMVII_UserError(eTyUEr::eReadFile,"No PDAL reader for point cloud \"" + aNameFile + "\"");
            return;
        }
        pdal::Options aOpts;
        aOpts.add("filename",aNameFile);
        aReader->setOptions(aOpts);

        pdal::PointTable aTable;
        aReader->prepare(aTable);
        pdal::PointViewSet aSetView = aReader->execute(aTable);

        // views are ordered by id, points by index: file order, deterministic
        for (const auto & aView : aSetView)
        {
            for (pdal::PointId aK=0 ; aK<aView->size() ; aK++)
            {
                this->mVPts.push_back(tPt(aView->getFieldAs<tREAL8>(pdal::Dimension::Id::X,aK),
                                          aView->getFieldAs<tREAL8>(pdal::Dimension::Id::Y,aK),
                                          aView->getFieldAs<tREAL8>(pdal::Dimension::Id::Z,aK)));
            }
        }
    }
    catch (const std::exception & anExc)
    {
        MMVII_UserError(eTyUEr::eReadFile,"Error reading point cloud \"" + aNameFile + "\": " + anExc.what());
    }
}

template void cTriangulation3D<tREAL4>::PdalInit(const std::string &);
template void cTriangulation3D<tREAL8>::PdalInit(const std::string &);
template void cTriangulation3D<tREAL16>::PdalInit(const std::string &);

/* ========================== */
/*          BENCH             */
/* ========================== */

/// Write points in LAS/LAZ with PDAL (scale 1e-3); LAS stores (V-Offset)/Scale in int32, so offset must be near the data
static void WritePdalCloud(const std::string & aName,const std::vector<cPt3dr> & aVPts,const cPt3dr & aOffset,bool Compressed)
{
    pdal::PointTable aTable;
    aTable.layout()->registerDim(pdal::Dimension::Id::X);
    aTable.layout()->registerDim(pdal::Dimension::Id::Y);
    aTable.layout()->registerDim(pdal::Dimension::Id::Z);

    pdal::PointViewPtr aView(new pdal::PointView(aTable));
    for (size_t aK=0 ; aK<aVPts.size() ; aK++)
    {
        aView->setField(pdal::Dimension::Id::X,aK,aVPts[aK].x());
        aView->setField(pdal::Dimension::Id::Y,aK,aVPts[aK].y());
        aView->setField(pdal::Dimension::Id::Z,aK,aVPts[aK].z());
    }
    pdal::BufferReader aBufReader;
    aBufReader.addView(aView);

    pdal::StageFactory aFactory;
    pdal::Stage * aWriter = aFactory.createStage("writers.las");
    MMVII_INTERNAL_ASSERT_always(aWriter!=nullptr,"No PDAL writers.las");
    pdal::Options aOpts;
    aOpts.add("filename",aName);
    aOpts.add("compression",Compressed ? "true" : "false");
    const std::string aNameCoord[3] = {"x","y","z"};
    for (int aK=0 ; aK<3 ; aK++)
    {
        aOpts.add("scale_"+aNameCoord[aK],"0.001");
        aOpts.add("offset_"+aNameCoord[aK],std::to_string(aOffset[aK]));
    }
    aWriter->setInput(aBufReader);
    aWriter->setOptions(aOpts);
    aWriter->prepare(aTable);
    aWriter->execute(aTable);
}

void BenchPdalCloud(cParamExeBench & aParam)
{
    if (! aParam.NewBench("PdalCloud")) return;

    // points on the 1e-3 grid of the file, so read back exactly up to double rounding
    cPt3dr aOffset(650000,6860000,100);  // integer offset, keeps the 1e-3 grid exact
    std::vector<cPt3dr> aVPts;
    for (int aK=0 ; aK<1000 ; aK++)
        aVPts.push_back(aOffset + cPt3dr((aK*137)%9973/1000.0, (aK*7919)%10007/1000.0, (aK*31)%1009/1000.0));

    std::string aDirTmp = cMMVII_Appli::CurrentAppli().TmpDirTestMMVII();
    for (const auto & aPost : {"las","laz"})
    {
        std::string aName = aDirTmp + "PdalCloud." + aPost;
        WritePdalCloud(aName,aVPts,aOffset,std::string(aPost)=="laz");
        MMVII_INTERNAL_ASSERT_bench(IsPdalCloudFile(aName),"IsPdalCloudFile");

        cTriangulation3D<tREAL8> aTri(aName);
        MMVII_INTERNAL_ASSERT_bench(aTri.NbPts()==aVPts.size(),"PdalCloud: number of points");
        MMVII_INTERNAL_ASSERT_bench(aTri.NbFace()==0,"PdalCloud: faces");
        for (size_t aK=0 ; aK<aVPts.size() ; aK++)
        {
            MMVII_INTERNAL_ASSERT_bench(Norm2(aTri.KthPts(aK)-aVPts[aK])<1e-6,"PdalCloud: point value or order");
        }
    }

    aParam.EndBench();
}

};
