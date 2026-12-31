#include "cMMVII_Appli.h"
#include "MMVII_Geom2D.h"
#include "MMVII_Geom3D.h"
#include "MMVII_Mappings.h"
#include "MMVII_2Include_Tiling.h"
#include "MMVII_PCSens.h"
#include "../Font/cFontDefinitions.h"
#include "MMVII_TLS.h"
#include "../PoseEstim/VisPoseAndStructure.h"

#include "happly.h"

#define WITH_MMV1_FUNCTION  false

namespace MMVII
{

/* ********************************************************** */
/*                                                            */
/*                 cTriangulation3D                           */
/*                                                            */
/* ********************************************************** */


using  namespace happly;

template <class Type> void cTriangulation3D<Type>::PlyWrite (const std::string & aNameFile,bool isBinary) const
{
  try
  {
   PLYData aPlyOut;
   //  convert Pts to array
   std::vector<std::array<double, 3>> aPlyPts;
   for (const auto & aPts : this->mVPts)
   {
       std::array<double,3> anArray;
       for (int aK=0 ; aK<3 ; aK++)
           anArray[aK] = aPts[aK];
       aPlyPts.push_back(anArray);
   }
   aPlyOut.addVertexPositions(aPlyPts);

   //  convert faces to vect
   std::vector<std::vector<size_t>> aPlyFaces;
   for (const auto & aFace : this->mVFaces)
   {
       std::vector<size_t> aVect;
       // aVect.push_back(3);
       for (int aK=0 ; aK<3 ; aK++)
           aVect.push_back(aFace[aK]);
       aPlyFaces.push_back(aVect);
   }
   aPlyOut.addFaceIndices(aPlyFaces);

   // Write data

   aPlyOut.write(aNameFile,  (isBinary?happly::DataFormat::Binary:happly::DataFormat::ASCII));
  }
  catch (const std::runtime_error &e)
  {
      MMVII_UserError(eTyUEr::eReadFile, std::string("Error writing PLY file \"") + aNameFile + "\": " + e.what());
  }
}

template <class Type> void cTriangulation3D<Type>::PlyInit(const std::string & aNameFile)
{
 try
 {
  PLYData aPlyF(aNameFile,false);
  auto aElementsNames = aPlyF.getElementNames();
  // Read points
  {
      std::vector<std::array<double, 3>> aVecPts = aPlyF.getVertexPositions() ;
      for (const auto & aPos : aVecPts)
      {
          tPt aP(aPos.at(0),aPos.at(1),aPos.at(2));
          this->mVPts.push_back(aP);
      }
  }

  // Read faces ("face" part is not mandatory in ply)
  if ( std::find(aElementsNames.begin(), aElementsNames.end(), "face")!= aElementsNames.end())
  {
      std::vector<std::vector<size_t>> aVFace =   aPlyF.getFaceIndices<size_t>();
      for (const auto & aFace : aVFace)
      {
          MMVII_INTERNAL_ASSERT_tiny(aFace.size()==3,"Bad face");
          this->AddFace(cPt3di(aFace[0],aFace[1],aFace[2]));
      }
  }
 }
 catch (const std::runtime_error &e)
 {
    MMVII_UserError(eTyUEr::eReadFile, std::string("Error reading PLY file \"") + aNameFile + "\": " + e.what());
 }

}

template <class Type> void cTriangulation3D<Type>::Bench()
{
/*
         There is a problem with testing on ply based on triangulation equality

         Will require more investigation,  for now test is MMVII_INTERNAL_ASSERT_Unresolved
*/
    std::string aDirI = cMMVII_Appli::CurrentAppli().InputDirTestMMVII() + "Ply/" ;

    tTriangulation3D  aTriTxt3D(aDirI+"MeshTxt.ply");
    tTriangulation3D  aTriBin3D(aDirI+"MeshBin.ply");

    MMVII_INTERNAL_ASSERT_Unresolved(aTriTxt3D.HeuristicAlmostEqual(aTriBin3D,1e-5,1e-5),"cTriangulation3D::Bench");
    //  With -1 on Tol Face : OK
    MMVII_INTERNAL_ASSERT_bench(aTriTxt3D.HeuristicAlmostEqual(aTriBin3D,1e-5,-1),"cTriangulation3D::Bench");
    //           bool  AlmostEqual (const cTriangulation<Dim> &,double)  const;

    // StdOut() << "SzP= " << aTriTxt3D.mVPts.size() << " " << aTriBin3D.mVPts.size() << std::endl;

    std::string aDirTmp = cMMVII_Appli::CurrentAppli().TmpDirTestMMVII();
    aTriBin3D.WriteFile(aDirTmp+"MeshBin.ply",true);
    aTriTxt3D.WriteFile(aDirTmp+"MeshTxt.ply",false);

    tTriangulation3D  aNewTriTxt3D(aDirTmp+"MeshTxt.ply");
    tTriangulation3D  aNewTriBin3D(aDirTmp+"MeshBin.ply");
    //  With -1 on Tol Face : OK
    MMVII_INTERNAL_ASSERT_bench(aTriBin3D.HeuristicAlmostEqual(aNewTriBin3D,1e-5,1e-5),"cTriangulation3D::Bench");
    MMVII_INTERNAL_ASSERT_bench(aTriTxt3D.HeuristicAlmostEqual(aNewTriTxt3D,1e-5,1e-5),"cTriangulation3D::Bench");

#if (WITH_MMV1_FUNCTION)
    cDataBoundedSet<tREAL8,3> * aMasq=  MMV1_Masq(aNewTriBin3D.BoxEngl().ToR(),aDirI+"AperiCloud_Basc_selectionInfo.xml");
    aNewTriBin3D.Filter(*aMasq);
    aNewTriBin3D.WriteFile(aDirTmp+"MeshFilteredBin.ply",true);

    //  BREAK_POINT("BENCHTRI");
    delete aMasq;
#endif
}

void BenchPly(cParamExeBench & aParam)
{
    if (! aParam.NewBench("Ply")) return;

    cTriangulation3D<tREAL8>::Bench();
    cTriangulation3D<tREAL16>::Bench();

    aParam.EndBench();
}


template <class Type>  cTriangulation3D<Type>::cTriangulation3D(const tVPt& aVP,const tVFace & aVF) :
        cTriangulation<Type,3>(aVP,aVF)
{
}

template <class Type>  cTriangulation3D<Type>::cTriangulation3D(const std::string & aName):
        cTriangulation<Type,3>(std::vector<tPt>())
{
    if (UCaseEqual(LastPostfix(aName),"ply"))
    {
       PlyInit(aName);
    }
    else
    {
       MMVII_UserError(eTyUEr::eBadPostfix,"Unknown postfix in cTriangulation3D");
    }
}

template <class Type> void cTriangulation3D<Type>::WriteFile(const std::string & aName,bool isBinary) const
{
    if (UCaseEqual(LastPostfix(aName),"ply"))
    {
       PlyWrite(aName,isBinary);
    }
    else
    {
       MMVII_UserError(eTyUEr::eBadPostfix,"Unknown postfix in cTriangulation3D");
    }
}

template <class Type> class cDevBiFace
{
   public :
      cDevBiFace(const cTriangle<Type,2> & aT1, const cTriangle<Type,2> & aT2);
      cTriangle<Type,2> mT1;
      cTriangle<Type,2> mT2;
};

template <class Type> cTriangle<Type,2>   cTriangulation3D<Type>::TriDevlpt(int aKF,int aNumSom) const
{
     return cIsometry3D<Type>::ToPlaneZ0(aNumSom,this->KthTri(aKF));
}


template <class Type> cDevBiFaceMesh<Type> cTriangulation3D<Type>::DoDevBiFace(int aKF1,int aKS1) const
{
     const  tFace & aFace1 = this->mVFaces[aKF1];
     int aIS1 = aFace1[aKS1];
     int aIS2 = aFace1[(aKS1+1)%3];
     cEdgeDual *  aE12 = this->mDualGr.GetEdgeOfSoms(aIS1,aIS2);
     MMVII_INTERNAL_ASSERT_tiny(aE12!=nullptr,"Bad edge in CheckOri3D");
     int aKF2 = aE12->GetOtherFace(aKF1,true);

     if (aKF2<0)
        return cDevBiFaceMesh<Type> ();

     cTriangle<Type,2> aT1 = TriDevlpt(aKF1,aKS1);  // cIsometry3D<Type>::ToPlaneZ0(aKS1,this->KthTri(aKF1));



     tFace aFace2 = this->mVFaces[aKF2];
     int aKS2 = IndOfSomInFace(aFace2,aIS2);
     cTriangle<Type,2> aT2 = cIsometry3D<Type>::ToPlaneZ0(aKS2,this->KthTri(aKF2),false);

     if (The_MMVII_DebugLevel>=The_MMVII_DebugLevel_InternalError_tiny)
     {
            Type aDif =  Norm2(this->KthPts(aIS1)-this->KthPts(aIS2)) -  Norm2(aT1.Pt(0)-aT1.Pt(1));
            Fake4ReleaseUseIt(aDif);
            MMVII_INTERNAL_ASSERT_tiny(std::abs(aDif)<1e-8,"Bad ToPlaneZ0");

            MMVII_INTERNAL_ASSERT_tiny(NormInf(aT1.Pt(0) )<1e-8,"Bad ToPlaneZ0");
            MMVII_INTERNAL_ASSERT_tiny(NormInf(aT2.Pt(0) )<1e-8,"Bad ToPlaneZ0");
            MMVII_INTERNAL_ASSERT_tiny(NormInf(aT1.Pt(1)-aT2.Pt(1) )<1e-8,"Bad ToPlaneZ0");

     }
     return cDevBiFaceMesh<Type> (aT1,aT2);
}



template <class Type> void cTriangulation3D<Type>::CheckOri3D()
{
     this->MakeTopo();


     int aNbBadOri = 0;
     int aNbEInt = 0;
     int aNbEExt = 0;
     for (size_t aKF1=0 ; aKF1<this->NbFace() ; aKF1++)
     {
          for (int aKS1=0 ; aKS1<3 ; aKS1++)
          {
              cDevBiFaceMesh<Type>  aDBF = DoDevBiFace(aKF1,aKS1);
              if (aDBF.Ok())
              {
                  if (! aDBF.WellOriented())
                     aNbBadOri++;
                  aNbEInt++;
              }
              else
              {
                  aNbEExt++;
              }
          }
     }
     StdOut() << " * NbEdgeInt=" << aNbEInt  << " NbEdgeExt=" << aNbEExt  <<  std::endl;
     StdOut() << " Non Orientable  Edges :  " << aNbBadOri <<  " on " << (aNbEInt+aNbEExt) << "\n" << std::endl;
}

template <class Type> void cTriangulation3D<Type>::CheckOri2D()
{
     int aNbOriP = 0;
     int aNbOriM = 0;
     for (size_t aKF=0 ; aKF<this->NbFace() ; aKF++)
     {
          cTriangle<Type,3> aT = this->KthTri(aKF);
          cPtxd<Type,3> aV = aT.KVect(0) ^aT.KVect(1);

          if (aV.z()>0)
             aNbOriP++;
          else
             aNbOriM++;
     }

     int aNbBadOri = std::min(aNbOriP,aNbOriM);
     StdOut() << " 2D-Bad Orientation " << aNbBadOri << " on " << this->NbFace() <<  "\n" << std::endl;
}

template <class Type> cBox2dr  cTriangulation3D<Type>::Box2D() const
{
    // create the bounding box of all points
    cTplBoxOfPts<tREAL8,2> aBoxObj;  // Box of object
    for (size_t aKP=0 ; aKP<this->NbPts() ; aKP++)
    {
        aBoxObj.Add(ToR(Proj(this->KthPts(aKP))));
    }
    // create the "compiled" box from the dynamix
    return aBoxObj.CurBox();
}

template <class Type>
   void cTriangulation3D<Type>::MakePatches
        (
             std::list<std::vector<int> > & aLPatches,
             tREAL8 aDistNeigh,
             tREAL8 aDistReject,
             int    aSzMin
         ) const
{
    cBox2dr aBox = Box2D();

    // indexation of all points
    cTiling<cTil2DTri3D<Type> >  aTileAll(aBox,true,this->NbPts()/20,this);
    for (size_t aKP=0 ; aKP<this->NbPts() ; aKP++)
    {
        aTileAll.Add(cTil2DTri3D<Type>(aKP));
    }

    // int aCpt=0;
    // indexation of all points selecte as center of patches
    cTiling<cTil2DTri3D<Type> >  aTileSelect(aBox,true,this->NbPts()/20,this);

    // parse all points
    for (size_t aKP=0 ; aKP<this->NbPts() ; aKP++)
    {
        cPt2dr aPt  = ToR(Proj(this->KthPts(aKP)));
        // if the points is not close to an existing center of patch : create a new patch
        if (aTileSelect.GetObjAtDist(aPt,aDistReject).empty())
        {
           //  Add it in the tiling of select
           aTileSelect.Add(cTil2DTri3D<Type>(aKP));
           // extract all the point close enough to the center
           auto aLIptr = aTileAll.GetObjAtDist(aPt,aDistNeigh);
           std::vector<int> aPatch; // the patch itself = index of points
           aPatch.push_back(aKP);  // add the center at begining
           for (const auto aPtrI : aLIptr)
           {
               if (aPtrI->Ind() !=aKP) // dont add the center twice
               {
                  aPatch.push_back(aPtrI->Ind());
               }
           }
           // some requirement on minimal size
           if ((int)aPatch.size() > aSzMin)
           {
              // aCpt += aPatch.size();
              aLPatches.push_back(aPatch);
           }
        }
    }
}

/* ********************************************************** */
/*                                                            */
/*                                                            */
/*                                                            */
/* ********************************************************** */

template <class Type> cDevBiFaceMesh<Type>::cDevBiFaceMesh() :
    mOk (false),
    mWellOriented (false),
    mT1 (tPt(0,0),tPt(0,0),tPt(0,0)),
    mT2 (tPt(0,0),tPt(0,0),tPt(0,0))
{
}

template <class Type> cDevBiFaceMesh<Type>::cDevBiFaceMesh(const cTriangle<Type,2> & aT1, const cTriangle<Type,2> & aT2) :
    mOk (true),
    mWellOriented (false),
    mT1 (aT1),
    mT2 (aT2)
{
    Type aY1 = aT1.Pt(2).y() ;
    Type aY2 = aT2.Pt(2).y() ;

    mWellOriented = ((aY1>=0) != (aY2>0)) ;
}

template <class Type> void cDevBiFaceMesh<Type>::AssertOk() const
{
      MMVII_INTERNAL_ASSERT_tiny(mOk,"Un-init cDevBiFaceMesh");
}


template <class Type> const cTriangle<Type,2> &  cDevBiFaceMesh<Type>::T1() const {AssertOk(); return mT1;}
template <class Type> const cTriangle<Type,2> &  cDevBiFaceMesh<Type>::T2() const {AssertOk(); return mT2;}
template <class Type> bool  cDevBiFaceMesh<Type>::Ok() const { return mOk;}
template <class Type> bool  cDevBiFaceMesh<Type>::WellOriented() const {AssertOk(); return mWellOriented;}

/*
      cDevBiFaceMesh(const cTriangle<Type,2> & aT1, const cTriangle<Type,2> & aT2);
      cDevBiFaceMesh();
      bool Ok() const;
      const cTriangle<Type,2> & T1() const;
      const cTriangle<Type,2> & T2() const;
      */



/* ========================== */
/*     INSTANTIATION          */
/* ========================== */

#define INSTANTIATE_TRI3D(TYPE)\
template class cTriangulation3D<TYPE>;\
template class cDevBiFaceMesh<TYPE>;


INSTANTIATE_TRI3D(tREAL4)
INSTANTIATE_TRI3D(tREAL8)
INSTANTIATE_TRI3D(tREAL16)


/* ********************************************************** */
/*                                                            */
/*                       cPlyVertices                         */
/*                                                            */
/* ********************************************************** */

cPlyVertices::cPlyVertices()
    : mPlyOut(new happly::PLYData)
{
}
cPlyVertices::~cPlyVertices()
{
    delete mPlyOut;
}

int cPlyVertices::AddVert(const std::array<double, 3> &aVert, const std::array<double, 3> &aColor)
{
    mPlyVerts.push_back(aVert);
    mPlyColors.push_back(aColor);
    return mPlyVerts.size() - 1;
}

int cPlyVertices::AddVert(const cPt3dr &aVert, const cPt3dr &aColor)
{
    mPlyVerts.push_back({aVert.x(),aVert.y(),aVert.z()});
    mPlyColors.push_back({aColor.x(),aColor.y(),aColor.z()});

    return mPlyVerts.size() - 1;
}

void cPlyVertices::DrawCharacter(const cPt3dr &startPosition, const cRotation3D<tREAL8> &aRot, double scale, const char c, const cPt3dr &color)
{
    const auto &fonts = cFontDefinitions::Default();
    const auto &data = fonts.GetFont("default_32x64").value().CharacterData(c);
    
    const auto &img = data.DIm();

    for (int y = 0; y < img.SzY(); y++) {
        for (int x = 0; x < img.SzX(); x++) {
            const auto value = img.GetV(cPt2di(x, y));

            if (value < 10) {
                continue;
            }

            const auto pos = startPosition + scale*aRot.Value(cPt3dr(x,y,0.));
            AddVert(pos, color);
        }
    }
}

void cPlyVertices::DrawString(const cPt3dr &startPosition, const cRotation3D<tREAL8> &aRot, double scale, const std::string &str, const cPt3dr &color) {
    const auto &fonts = cFontDefinitions::Default();
    const auto &data = fonts.GetFont("default_32x64").value().CharacterData(' ');   

    auto position = cPt3dr(startPosition.x(), startPosition.y(), startPosition.z());
    
    for (const auto c : str) {
        DrawCharacter(position, aRot, scale, c, color);

        position += aRot.Value(cPt3dr(data.DIm().SzX() * scale, 0.,0.));//,aRot.Value(cPt3dr(data.DIm().SzX() * scale, 0.,0.));
    }

}

cPt2dr cPlyVertices::StringSize(const double scale, const std::string &str) {
    const auto &fonts = cFontDefinitions::Default();
    const auto &data = fonts.GetFont("default_32x64").value().CharacterData(' ');   

    const auto &size = data.DIm().Sz();

    return {size.x() * scale * str.size(), size.y() * scale};
}

void cPlyVertices::AddLine(const cPt3dr &aStartVertice, const cPt3dr &aEndVertice, const cPt3dr &aColor) {
    auto startId = AddVert(aStartVertice, aColor);
    auto endId = AddVert(aEndVertice, aColor);
    auto middleId = AddVert(aEndVertice, aColor);

    mPlyFacesIndices.push_back({ static_cast<uint32_t>(startId), static_cast<uint32_t>(endId), static_cast<uint32_t>(middleId) });
    mPlyFacesColors.push_back({ aColor.x(), aColor.y(), aColor.z() });
}

void cPlyVertices::DrawLineAsVert(
        const cPt3dr &aStartVertice,
        const cPt3dr &aEndVertice,
        const cPt3dr &aColor,
        const tREAL8 aSpacingBetweenPoints
    )
{
    MMVII_INTERNAL_ASSERT_tiny(aSpacingBetweenPoints > 0, "Spacing between points must be strictly positive.");

    auto distance = Norm2(aEndVertice - aStartVertice);
    // spacing between points is adapted to ctual distance to force to have points on start and end
    int pointsHalfCount = (int)(distance / aSpacingBetweenPoints+0.5)/2;

    auto aSpacingBetweenPointsBis = distance/(pointsHalfCount*2);
    auto stepVertice = aSpacingBetweenPointsBis * (aEndVertice - aStartVertice) / distance;

    for (int i = 0; i <= pointsHalfCount*2; i++) {
        AddVert(
            aStartVertice + stepVertice * (tREAL8)i,
            aColor
        );
    }
}

void cPlyVertices::Draw3DPlusAsVert(
        const cPt3dr &aOrigin,
        const cPt3dr &aColor,
        const tREAL8 aLength,
        const tREAL8 aSpacingBetweenPoints
    )
{
    MMVII_INTERNAL_ASSERT_tiny(aSpacingBetweenPoints > 0, "Spacing between points must be strictly positive.");
    auto const halfLength =  aLength / 2.;

    // x
    auto const xStartVert = cPt3dr(
        aOrigin.x() - halfLength,
        aOrigin.y(),
        aOrigin.z()
    );
    auto const xEndVert = cPt3dr(
        aOrigin.x() + halfLength,
        aOrigin.y(),
        aOrigin.z()
    );
    DrawLineAsVert(xStartVert, xEndVert, aColor, aSpacingBetweenPoints);

    // y
    auto const yStartVert = cPt3dr(
        aOrigin.x(),
        aOrigin.y() - halfLength,
        aOrigin.z()
    );
    auto const yEndVert = cPt3dr(
        aOrigin.x(),
        aOrigin.y() + halfLength,
        aOrigin.z()
    );
    DrawLineAsVert(yStartVert, yEndVert, aColor, aSpacingBetweenPoints);

    // z
    auto const zStartVert = cPt3dr(
        aOrigin.x(),
        aOrigin.y(),
        aOrigin.z() - halfLength
    );
    auto const zEndVert = cPt3dr(
        aOrigin.x(),
        aOrigin.y(),
        aOrigin.z() + halfLength
    );
    DrawLineAsVert(zStartVert, zEndVert, aColor, aSpacingBetweenPoints);
}

void cPlyVertices::Draw3DCrossAsVert(
        const cPt3dr &aOrigin,
        const cPt3dr &aColor,
        const tREAL8 aLength,
        const tREAL8 aSpacingBetweenPoints
)
{
    MMVII_INTERNAL_ASSERT_tiny(aSpacingBetweenPoints > 0, "Spacing between points must be strictly positive.");

    auto const halfLength = aLength / 2. / sqrt(3.);

    auto const xyStart = cPt3dr(
        aOrigin.x() - halfLength,
        aOrigin.y() - halfLength,
        aOrigin.z() - halfLength
    );

    auto const xyEnd = cPt3dr(
        aOrigin.x() + halfLength,
        aOrigin.y() + halfLength,
        aOrigin.z() + halfLength
    );
    DrawLineAsVert(xyStart, xyEnd, aColor, aSpacingBetweenPoints);

    auto const xypStart = cPt3dr(
        aOrigin.x() + halfLength,
        aOrigin.y() - halfLength,
        aOrigin.z() - halfLength
    );

    auto const xypEnd = cPt3dr(
        aOrigin.x() - halfLength,
        aOrigin.y() + halfLength,
        aOrigin.z() + halfLength
    );
    DrawLineAsVert(xypStart, xypEnd, aColor, aSpacingBetweenPoints);

    auto const yzStart = cPt3dr(
        aOrigin.x() + halfLength,
        aOrigin.y() + halfLength,
        aOrigin.z() - halfLength
    );

    auto const yzEnd = cPt3dr(
        aOrigin.x() - halfLength,
        aOrigin.y() - halfLength,
        aOrigin.z() + halfLength
    );

    DrawLineAsVert(yzStart, yzEnd, aColor, aSpacingBetweenPoints);

    auto const yzpStart = cPt3dr(
        aOrigin.x() - halfLength,
        aOrigin.y() + halfLength,
        aOrigin.z() - halfLength
    );

    auto const yzpEnd = cPt3dr(
        aOrigin.x() + halfLength,
        aOrigin.y() - halfLength,
        aOrigin.z() + halfLength
    );

    DrawLineAsVert(yzpStart, yzpEnd, aColor, aSpacingBetweenPoints);
}

void cPlyVertices::addFaces(std::vector<std::vector<uint32_t>>& indices, std::vector<std::array<double, 3>>& colors) {
    MMVII_INTERNAL_ASSERT_tiny(indices.size() == colors.size(), "colors vector argument must be the same size as the indices vector.");

    const std::string faceName = "face";
    auto size = indices.size();

    if (!mPlyOut->hasElement(faceName)) {
        mPlyOut->addElement(faceName, size);
    }

    mPlyOut->getElement(faceName).addListProperty<uint32_t>("vertex_indices", indices);

    std::vector<unsigned char> r(size);
    std::vector<unsigned char> g(size);
    std::vector<unsigned char> b(size);

    for (size_t i = 0; i < size; i++)
    {
        const auto color = colors[i];
        r[i] = static_cast<unsigned char>(color[0] * 255.);
        g[i] = static_cast<unsigned char>(color[1] * 255.);
        b[i] = static_cast<unsigned char>(color[2] * 255.);
    }

    mPlyOut->getElement(faceName).addProperty<unsigned char>("red", r);
    mPlyOut->getElement(faceName).addProperty<unsigned char>("green", g);
    mPlyOut->getElement(faceName).addProperty<unsigned char>("blue", b);
}

void cPlyVertices::ToPly(const std::string & aFileName, bool aIsBinary)
{
    mPlyOut->addVertexPositions(mPlyVerts); // can be done only once with happly?!
    mPlyOut->addVertexColors(mPlyColors);
    addFaces(mPlyFacesIndices, mPlyFacesColors);
    mPlyOut->write(aFileName,(aIsBinary?happly::DataFormat::Binary:happly::DataFormat::ASCII));
    delete mPlyOut; // reset for new ply
    mPlyOut =new happly::PLYData;
}


// ----------------------------------------------------------------------

cPt3dr getNextColor(double& aCurrHue) {
    // add golden ratio to maximize hue difference
    aCurrHue = std::fmod(aCurrHue + 0.61803398874989, 1.);

    double s = 0.85; // saturation
    double v = 0.95; // value

    // HSV to RGB
    int i = aCurrHue * 6;
    double f = aCurrHue * 6 - i;
    double p = v * (1. - s);
    double q = v * (1. - f * s);
    double t = v * (1. - (1. - f) * s);

    switch (i % 6) {
        case 0: return {v, t, p};
        case 1: return {q, v, p};
        case 2: return {p, v, t};
        case 3: return {p, q, v};
        case 4: return {t, p, v};
        default: return {v, p, q};
    }
}


/* ********************************************************** */
/*                                                            */
/*                   cAppli_VisuPoseStr3D                     */
/*                                                            */
/* ********************************************************** */

void cAppli_VisuPoseStr3D::AddPointCould(cPlyVertices& aPlyverts, cTLS* aScan, int aTLSCloudDezoom, cPt3dr aScanColor, bool aOnlyEdges)
{
    if (aTLSCloudDezoom<=0)
        return;

    cImGrad<tREAL4> aMask({1,1});
    if (aOnlyEdges)
        aMask = Deriche(aScan->GetRasterDistance(),0.1);

    int aStep = 1;
    for (int i=1;i<aTLSCloudDezoom;++i)
        aStep *= 2;
    for (int l = 0 ; l < aScan->PixelDomain().Sz().y(); l+=aStep)
        for (int c = 0 ; c < aScan->PixelDomain().Sz().x(); c+=aStep)
        {
            if ((!aOnlyEdges) || (Norm2(aMask.Grad(cPt2di(c,l)))>0.01))
                aPlyverts.AddVert(aScan->Image2Ground(cPt2di(c,l)), aScanColor * aScan->Image2Intensity(cPt2di(c,l)));
        }
}
};
