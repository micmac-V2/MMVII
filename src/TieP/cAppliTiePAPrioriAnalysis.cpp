#include "MMVII_PCSens.h"
#include "MMVII_Tpl_GraphStruct.h"
/**
   \file cAppliTiePAPrioriAnalysis.cpp

   \brief command "TieP-APrioriAnalysis" : analysis of tie points by pairs of images
*/

namespace MMVII
{

namespace  NS_TiePAPrioriAnalysis {

/* ********************************************** */
/*                                                */
/*          Definition of class of graphe         */
/*                                                */
/* ********************************************** */



/// Attribute of a vertex : one image and its meta data
class cTiePA_Vertex
{
     public :
        cTiePA_Vertex(const std::string & aFullNameIm,const cPhotogrammetricProject & aPhProj);

        const std::string    & NameIm()   const {return mNameIm;}
        const cMetaDataImage & MetaData() const {return mMetaData;}

     private :
        std::string     mNameIm;    ///< Name of the image, without directory
        cMetaDataImage  mMetaData;
};

/// Attribute of an oriented edge S1->S2 : inertia of the tie points in the image S1
/** Width and area are computed from the standard deviations (sqrt of the eigen values) */
class cTiePA_Oriented
{
     public :
        /// Use P1 of the pairs if IsDirect, else P2; aVertex is S1, aSetH must not be empty
        cTiePA_Oriented(const cSetHomogCpleIm & aSetH,bool IsDirect,const cTiePA_Vertex & aVertex);

        /// Raw sums (not normalized) over x (variable 1) and y (variable 2)
        const tMatIn2r & Inertia() const {return mInertia;}
        tREAL8 Width()    const {return mWidth;}     ///< Smallest std dev, in pixels
        tREAL8 Area()     const {return mArea;}      ///< Product of the std devs, in pixels^2
        tREAL8 RelWidth() const {return mRelWidth;}  ///< Width / diagonal of the image
        tREAL8 RelArea()  const {return mRelArea;}   ///< Area / number of pixels

     private :
        tMatIn2r  mInertia;
        tREAL8    mWidth;
        tREAL8    mArea;
        tREAL8    mRelWidth;
        tREAL8    mRelArea;
};

/// Attribute of a non oriented edge : values common to the two directions
 // AI:MPD:rajouter les champs mRelWidth et mRelWidth, le constructeur prend
// en parametre les deux attribut non oriente et le CpleHom
// les valeur de mRelWidth sont la moyenne des deux attrib non or
// ajjoute aussi un champ mCost qui vaut mRelWidth * CpleHom.NbPts()
// memorise aussi le nombre CpleHom.NbPts()

class cTiePA_Sym
{
     public :
        /// aAttr12 and aAttr21 are the two oriented attributes of the edge, computed from aSetH
        cTiePA_Sym(const cTiePA_Oriented & aAttr12,const cTiePA_Oriented & aAttr21,const cSetHomogCpleIm & aSetH);

        size_t NbPts()    const {return mNbPts;}     ///< Number of tie points
        tREAL8 RelWidth() const {return mRelWidth;}  ///< Average of the two oriented values
        tREAL8 RelArea()  const {return mRelArea;}   ///< Average of the two oriented values
        tREAL8 Cost()     const {return mCost;}      ///< RelWidth * NbPts

     private :
        size_t  mNbPts;
        tREAL8  mRelWidth;
        tREAL8  mRelArea;
        tREAL8  mCost;
};

typedef cVG_Graph<cTiePA_Vertex,cTiePA_Oriented,cTiePA_Sym>   tGraphTiePA;
typedef cVG_Vertex<cTiePA_Vertex,cTiePA_Oriented,cTiePA_Sym>  tVertexTiePA;
typedef cVG_Edge<cTiePA_Vertex,cTiePA_Oriented,cTiePA_Sym>    tEdgeTiePA;

cTiePA_Vertex::cTiePA_Vertex(const std::string & aFullNameIm,const cPhotogrammetricProject & aPhProj) :
   mNameIm    (FileOfPath(aFullNameIm,false)),
   mMetaData  (aPhProj.GetMetaData(aFullNameIm))
{
}

cTiePA_Oriented::cTiePA_Oriented(const cSetHomogCpleIm & aSetH,bool IsDirect,const cTiePA_Vertex & aVertex)
{
    for (const auto & aCple : aSetH.SetH())
    {
        const cPt2dr & aPt = aCple.Pt(IsDirect);
        mInertia.Add(aPt.x(),aPt.y());
    }


    const auto [aVP1,aVP2] = mInertia.EigenVal();  // variances, aVP1 >= aVP2
    mWidth = std::sqrt(aVP2);
    mArea  = std::sqrt(aVP1) * mWidth;

    const cPt2di aSz = aVertex.MetaData().NbPixels();
    mRelWidth = mWidth / Norm2(ToR(aSz));
    mRelArea  = mArea / (tREAL8(aSz.x()) * aSz.y());
}

cTiePA_Sym::cTiePA_Sym(const cTiePA_Oriented & aAttr12,const cTiePA_Oriented & aAttr21,const cSetHomogCpleIm & aSetH) :
   mNbPts     (aSetH.NbH()),
   mRelWidth  ((aAttr12.RelWidth() + aAttr21.RelWidth()) / 2.0),
   mRelArea   ((aAttr12.RelArea()  + aAttr21.RelArea())  / 2.0),
   mCost      (mRelWidth * mNbPts)
{
}


/* *********************************************************************** */
/*                                                                         */
/*                         cAppli_TiePAPrioriAnalysis                      */
/*                                                                         */
/* *********************************************************************** */



/// Analysis of a folder of tie points : graph of the image pairs, with dispersion indicators
class cAppli_TiePAPrioriAnalysis : public cMMVII_Appli
{
     public :
        cAppli_TiePAPrioriAnalysis(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec);
        int Exe() override;
        cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override ;
        cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override ;

     private :
        /// CSV report, one line per non oriented edge, in a folder named after the TieP directory
        void MakeReportPairs();

        tVertexTiePA & I2Vertex(int aNum)  {return *static_cast<tVertexTiePA*>(*mMapIV.I2Obj(aNum,false));};


        cPhotogrammetricProject  mPhProj;
        tGraphTiePA              mGraph;   ///< One vertex per image having tie points
        t2MapPtrInt              mMapIV;   ///< Numbering of the vertices of mGraph (tVertexTiePA* stored as void*)
};

cAppli_TiePAPrioriAnalysis::cAppli_TiePAPrioriAnalysis(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec) :
   cMMVII_Appli     (aVArgs,aSpec),
   mPhProj          (*this)
{
}

cCollecSpecArg2007 & cAppli_TiePAPrioriAnalysis::ArgObl(cCollecSpecArg2007 & anArgObl)
{
    return anArgObl
           <<  mPhProj.DPTieP().ArgDirInMand()
    ;
}

cCollecSpecArg2007 & cAppli_TiePAPrioriAnalysis::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
    return anArgOpt;
}

int cAppli_TiePAPrioriAnalysis::Exe()
{
   mPhProj.FinishInit();


   t2MapStrInt aMapName;  // name of image -> index in mMapIV
   for (const auto & aNameIm : mPhProj.ReadImagesHavingTiep())
   {
       tVertexTiePA * aVertex = mGraph.NewVertex(cTiePA_Vertex(DirProject()+aNameIm,mPhProj));
       aMapName.Add(aNameIm);
       mMapIV.Add(aVertex);
   }


   for (const auto & [aNameIm1,aNameIm2] : mPhProj.ReadPairImageHavingTiep())
   {
       cSetHomogCpleIm aSetH;
       mPhProj.ReadHomol(aSetH,aNameIm1,aNameIm2);
       if (aSetH.NbH() > 0)
       {

           tVertexTiePA & aV1 = I2Vertex(aMapName.Obj2I(aNameIm1));
           tVertexTiePA & aV2 = I2Vertex(aMapName.Obj2I(aNameIm2));
           const cTiePA_Oriented aAttr12(aSetH,true ,aV1.Attr());
           const cTiePA_Oriented aAttr21(aSetH,false,aV2.Attr());

           const cTiePA_Sym      aAttrSym(aAttr12,aAttr21,aSetH);

           mGraph.AddEdge(aV1,aV2,aAttr12,aAttr21,aAttrSym);
       }
   }

   MakeReportPairs();

   return EXIT_SUCCESS;
}

void cAppli_TiePAPrioriAnalysis::MakeReportPairs()
{
    const std::string anId = "Pairs";

    SetReportSubDir(mPhProj.DPTieP().DirIn());
    InitReportCSV(anId,"csv",false,{"Im1","Im2","Cost","NbPts","AreaRel","WidthRel"});

    for (const auto & aV1 : mGraph.AllVertices())
    {
        for (const auto & anE : aV1->EdgesSucc())
        {
            if (anE->IsDirInit())  // each non oriented edge only once
            {
                const cTiePA_Sym & aSym = anE->AttrSym();
                AddOneReportCSV
                (
                    anId,
                    {
                        aV1->Attr().NameIm(),
                        anE->Succ().Attr().NameIm(),
                        ToStr(aSym.Cost()),
                        ToStr(aSym.NbPts()),
                        ToStr(aSym.RelArea()),
                        ToStr(aSym.RelWidth())
                    }
                );
            }
        }
    }
}

} // NS_TiePAPrioriAnalysis

using namespace NS_TiePAPrioriAnalysis;

tMMVII_UnikPApli Alloc_TiePAPrioriAnalysis(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
   return tMMVII_UnikPApli(new cAppli_TiePAPrioriAnalysis(aVArgs,aSpec));
}

cSpecMMVII_Appli  TheSpec_TiePAPrioriAnalysis
(
     "TieP-APrioriAnalysis",
      Alloc_TiePAPrioriAnalysis,
      "A priori analysis of tie points",
      {eApF::TieP},
      {eApDT::TieP},
      {eApDT::Csv},
      __FILE__
);


}; // MMVII
