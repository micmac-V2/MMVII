#include "MMVII_PCSens.h"
#include "MMVII_Tpl_GraphStruct.h"
#include "MMVII_Tpl_GraphAlgo_SPCC.h"
#include "MMVII_Tpl_ElemStrToVal.h"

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



/// Thresholds selecting the edges of the graph
struct cThrEdgeTiePA
{
    int    mMinNbPts    = 20;    ///< Number of tie points
    tREAL8 mMinRelWidth = 0.1;   ///< Width / diagonal of the image
    tREAL8 mMinRelArea  = 0.05;  ///< Area / number of pixels

    ARG2007_STRUCT_FIELDS (
        mMinNbPts,FieldSem({eTA2007::HDV,{eTA2007::AddCom,"Min number of tie points"}}),
        mMinRelWidth,FieldSem({eTA2007::HDV,{eTA2007::AddCom,"Min relative width"}}),
        mMinRelArea,FieldSem({eTA2007::HDV,{eTA2007::AddCom,"Min relative area"}})
    )
};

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
/** Width and area are those of the ellipse which, uniformly filled, would have the same inertia:
    semi axes are twice the standard deviations (sqrt of the eigen values) */
class cTiePA_Oriented
{
     public :
        /// Use P1 of the pairs if IsDirect, else P2; aVertex is S1, aSetH must not be empty
        cTiePA_Oriented(const cSetHomogCpleIm & aSetH,bool IsDirect,const cTiePA_Vertex & aVertex);

        /// Raw sums (not normalized) over x (variable 1) and y (variable 2)
        const tMatIn2r & Inertia() const {return mInertia;}
        tREAL8 Width()    const {return mWidth;}     ///< Small axis of the ellipse, in pixels
        tREAL8 Area()     const {return mArea;}      ///< Surface of the ellipse, in pixels^2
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


class cTiePA_Sym
{
     public :
        /// aAttr12 and aAttr21 are the two oriented attributes of the edge, computed from aSetH
        cTiePA_Sym(const cTiePA_Oriented & aAttr12,const cTiePA_Oriented & aAttr21,const cSetHomogCpleIm & aSetH);

        size_t NbPts()    const {return mNbPts;}     ///< Number of tie points
        tREAL8 RelWidth() const {return mRelWidth;}  ///< Average of the two oriented values
        tREAL8 RelArea()  const {return mRelArea;}   ///< Average of the two oriented values
        tREAL8 Gain()     const {return mGain;}      ///< RelWidth * NbPts

     private :
        size_t  mNbPts;
        tREAL8  mRelWidth;
        tREAL8  mRelArea;
        tREAL8  mGain;
};

typedef cVG_Graph<cTiePA_Vertex,cTiePA_Oriented,cTiePA_Sym>   tGraphTiePA;
typedef cVG_Vertex<cTiePA_Vertex,cTiePA_Oriented,cTiePA_Sym>  tVertexTiePA;
typedef cVG_Edge<cTiePA_Vertex,cTiePA_Oriented,cTiePA_Sym>    tEdgeTiePA;

/// Sub-graph of the edges whose values are all above the thresholds, all vertices are kept
class cSubGrTiePA : public cAlgo_ParamVG<tGraphTiePA>
{
     public :
        cSubGrTiePA(const cThrEdgeTiePA & aThr) : mThr (aThr) {}

        bool InsideEdge(const tEdgeTiePA & anE) const override
        {
            const cTiePA_Sym & aSym = anE.AttrSym();
            return    (static_cast<int>(aSym.NbPts()) > mThr.mMinNbPts)
                   && (aSym.RelWidth() > mThr.mMinRelWidth)
                   && (aSym.RelArea()  > mThr.mMinRelArea);
        }
        tREAL8 WeightEdge(const    tEdge & anE) const override
        {
            const cTiePA_Sym & aSym = anE.AttrSym();
            return -aSym.Gain();
        }


     private :
        cThrEdgeTiePA mThr;
};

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
    mWidth = 4.0 * std::sqrt(aVP2);                           // full small axis : 2 * (2 sigma2)
    mArea  = 4.0 * M_PI * std::sqrt(aVP1) * std::sqrt(aVP2);  // PI * (2 sigma1) * (2 sigma2)

    const cPt2di aSz = aVertex.MetaData().NbPixels();
    mRelWidth = mWidth / MinAbsCoord(aSz)   ;// Norm2(ToR(aSz));
    mRelArea  = mArea / (tREAL8(aSz.x()) * aSz.y());
}

cTiePA_Sym::cTiePA_Sym(const cTiePA_Oriented & aAttr12,const cTiePA_Oriented & aAttr21,const cSetHomogCpleIm & aSetH) :
   mNbPts     (aSetH.NbH()),
   mRelWidth  ((aAttr12.RelWidth() + aAttr21.RelWidth()) / 2.0),
   mRelArea   ((aAttr12.RelArea()  + aAttr21.RelArea())  / 2.0),
   mGain      (mRelWidth * mNbPts)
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
        /** Text report "ConnectivityAnalysis.txt" : connected components of the thresholded graph,
            given as a spanning forest of maximal gain; to call after MakeReportPairs (same folder) */
        void MakeReportConnectivity(const cVG_Forest<tGraphTiePA> & aForest);
        /// One line describing an edge : the two images and the attributes of the edge
        static std::string  StrEdge(tEdgeTiePA & anE);

        tVertexTiePA & I2Vertex(int aNum)  {return *static_cast<tVertexTiePA*>(*mMapIV.I2Obj(aNum,false));};


        cPhotogrammetricProject  mPhProj;
        tGraphTiePA              mGraph;   ///< One vertex per image having tie points
        t2MapPtrInt              mMapIV;   ///< Numbering of the vertices of mGraph (tVertexTiePA* stored as void*)
        cThrEdgeTiePA            mThrEdge; ///< Thresholds of the sub-graph used for connected components
        std::string              mPatIm = ".*"; ///< Pattern selecting the images to analyse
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
    return anArgOpt
           <<  AOpt2007(mThrEdge,"ThrEdge","Thresholds of the edges, for connected components",{eTA2007::HDV})
           <<  AOpt2007(mPatIm,"Pattern","Pattern to select images among those having tie points",{eTA2007::HDV})
    ;
}

int cAppli_TiePAPrioriAnalysis::Exe()
{
   mPhProj.FinishInit();


   t2MapStrInt aMapName;  // name of image -> index in mMapIV
   for (const auto & aNameIm : mPhProj.ReadImagesHavingTiep())
   {
       if (! MatchRegex(aNameIm,mPatIm)) continue;
       tVertexTiePA * aVertex = mGraph.NewVertex(cTiePA_Vertex(DirProject()+aNameIm,mPhProj));
       aMapName.Add(aNameIm);
       mMapIV.Add(aVertex);
   }
   if (mGraph.NbVertex()==0)
   {
       MMVII_UserError(eTyUEr::eBadOptParam,"No image with tie points selected by pattern " + mPatIm);
   }


   for (const auto & [aNameIm1,aNameIm2] : mPhProj.ReadPairImageHavingTiep())
   {
       if ((! MatchRegex(aNameIm1,mPatIm)) || (! MatchRegex(aNameIm2,mPatIm))) continue;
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



  // const auto aListCC = cAlgoCC<tGraphTiePA>::All_ConnectedComponent(mGraph,aSubGr);
  // StdOut() << "Number of connected components : " << aListCC.size() << std::endl;

   const cSubGrTiePA aSubGr(mThrEdge);
   cVG_Forest<tGraphTiePA>   aForest(mGraph);
   cAlgoSP<tGraphTiePA> anAlgo;
   anAlgo.MinimumSpanningForestOfWholeGraph(aForest,mGraph,aSubGr);

   /* AI:MPD:
    * A partir de aForest Ecrit un fichier texte dans la directory de report,
    * (nom "ConnectivityAnalysis.txt"
    * si il y a plusieur arbres , imrpime (en anglais) Graphe non connexe
    * puis pour chaque arbre imprime un separateur "--------- Numero de composant K ----------"
    * puis la liste des images
    *
    * Si il y a un seul arbre : calcul l'arc de gain minimal de cet arbre et imprime
    * Graphe connexe , arc le plus faible , avec le nom des deux images et les parametre (nb de point , width, area )

   */


   MakeReportPairs();
   MakeReportConnectivity(aForest);



   return EXIT_SUCCESS;
}

void cAppli_TiePAPrioriAnalysis::MakeReportPairs()
{
    const std::string anId = "Pairs";

    SetReportSubDir(mPhProj.DPTieP().DirIn());
    InitReportCSV(anId,"csv",false,{"Im1","Im2","Gain","NbPts","AreaRel","WidthRel"});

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
                        ToStr(aSym.Gain()),
                        ToStr(aSym.NbPts()),
                        ToStr(aSym.RelArea()),
                        ToStr(aSym.RelWidth())
                    }
                );
            }
        }
    }
}

std::string  cAppli_TiePAPrioriAnalysis::StrEdge(tEdgeTiePA & anE)
{
    tEdgeTiePA & aE12 = *anE.EdgeInitOr();  // so that images are printed in the order of names
    const cTiePA_Sym & aSym = aE12.AttrSym();

    return    aE12.VertexInit().Attr().NameIm() + " " + aE12.Succ().Attr().NameIm()
            + " : NbPts=" + ToStr(aSym.NbPts())
            + " Gain=" + ToStr(aSym.Gain())
            + " RelWidth=" + ToStr(aSym.RelWidth())
            + " RelArea=" + ToStr(aSym.RelArea());
}

void cAppli_TiePAPrioriAnalysis::MakeReportConnectivity(const cVG_Forest<tGraphTiePA> & aForest)
{
    // one component by tree : sorted names of images, and weakest edge (nullptr for a single image)
    struct cCompo
    {
        std::vector<std::string>  mNames;
        tEdgeTiePA *              mWeakest = nullptr;
    };

    std::vector<cCompo> aVCompo;
    for (const auto & aTree : aForest.VTrees())
    {
        cCompo aCompo;
        for (const auto & aV : aTree.Vertices())
            aCompo.mNames.push_back(aV->Attr().NameIm());
        std::sort(aCompo.mNames.begin(),aCompo.mNames.end());

        for (const auto & anE : aTree.Edges())
            if ((aCompo.mWeakest==nullptr) || (anE->AttrSym().Gain() < aCompo.mWeakest->AttrSym().Gain()))
                aCompo.mWeakest = anE;

        aVCompo.push_back(aCompo);
    }
    // biggest components first, then order of names
    std::sort
    (
        aVCompo.begin(),aVCompo.end(),
        [](const cCompo & aC1,const cCompo & aC2)
        {
            if (aC1.mNames.size() != aC2.mNames.size())  return aC1.mNames.size() > aC2.mNames.size();
            return aC1.mNames < aC2.mNames;
        }
    );

    cMMVII_Ofs aFile(DirReport()+"ConnectivityAnalysis.txt",eFileModeOut::CreateText);
    std::ofstream & anOfs = aFile.Ofs();

    // header : parameters used to select the edges
    anOfs << "TieP directory : " << mPhProj.DPTieP().DirIn() << "\n";
    anOfs << "Pattern of images : " << mPatIm << "\n";
    anOfs << "Selected edges : NbPts > " << mThrEdge.mMinNbPts
          << " , RelWidth > " << mThrEdge.mMinRelWidth
          << " , RelArea > " << mThrEdge.mMinRelArea << "\n\n";

    if (aVCompo.size()==1)
    {
        anOfs << "Graph is connected\n";
        if (aVCompo[0].mWeakest)
            anOfs << "Weakest edge : " << StrEdge(*aVCompo[0].mWeakest) << "\n";
        return;
    }

    anOfs << "Graph is not connected\n";
    std::map<std::string,size_t> aName2Compo;  // name of image -> number of its component
    for (size_t aK=0 ; aK<aVCompo.size() ; aK++)
    {
        anOfs << "--------- Component " << aK+1 << " ----------\n";
        for (const auto & aName : aVCompo[aK].mNames)
        {
            anOfs << aName << "\n";
            aName2Compo[aName] = aK;
        }
        if (aVCompo[aK].mWeakest)
            anOfs << "Weakest edge : " << StrEdge(*aVCompo[aK].mWeakest) << "\n";
    }

    // for each pair of components, the edge of maximal gain among those rejected by the thresholds
    std::map<std::pair<size_t,size_t>,tEdgeTiePA*> aBestLinks;
    for (const auto & anE : mGraph.AllEdges_DirInit())
    {
        const size_t aK1 = aName2Compo.at(anE->VertexInit().Attr().NameIm());
        const size_t aK2 = aName2Compo.at(anE->Succ().Attr().NameIm());
        if (aK1==aK2) continue;

        tEdgeTiePA * & aBest = aBestLinks[std::minmax(aK1,aK2)];
        if ((aBest==nullptr) || (anE->AttrSym().Gain() > aBest->AttrSym().Gain()))
            aBest = anE;
    }

    anOfs << "--------- Best links between components ----------\n";
    if (aBestLinks.empty())
        anOfs << "No edge between any pair of components\n";
    for (const auto & [aPair,anE] : aBestLinks)
        anOfs << "Components " << aPair.first+1 << " - " << aPair.second+1 << " : " << StrEdge(*anE) << "\n";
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
