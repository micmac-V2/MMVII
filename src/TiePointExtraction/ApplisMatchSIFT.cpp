#include "MMVII_DeclareCste.h"
#include "MMVII_Tpl_Images.h"
#include "MMVII_Sensor.h"
#include "MMVII_MeasuresIm.h"
#include "MMVII_DeclareAllCmd.h"
#include <set>
#include <map>
#include <memory>

#include <cstdlib>						// C standard library
#include <cstdio>						// C I/O (for sscanf)
#include <cstring>						// string manipulation
#include <fstream>						// file I/O
#include <vector>

#include "ANN/ANN.h"					// ANN declarations
//#include <ANN/ANN.h>					// ANN declarations
#include "KeyPoint.h"
#include "outilsstring/Stringpp.hpp"
#include "AppariementDescripteurs.hpp"
#include "FiltrageVoisinage.h"
#include "FiltrageAppariementUnique.h"
#include "FiltrageSigne.hpp"

#include "ResultMEC.h"
#include "t2d.hpp"
#include "t3d.hpp"

#include "EmprisesClicheCliche.hpp"

void SIFT2RootSIFT(KeyPoint & kp){
  std::vector<double> desc(kp.desc().size());
  //Normalisation L1
  double normL1=0;
  //  std::cout<<"\nnouveau :"<<std::endl;
  //for(KeyPoint::const_iterator i=kp.begin();i!=kp.end();++i){std::cout<<(double)(*i)<<" ";}
  //std::cout<<std::endl;
  /*
  double normL2=0;
  for(KeyPoint::const_iterator i=kp.begin();i!=kp.end();++i){normL2=normL2+std::pow((double)(*i),2.0);}
  normL2=sqrt(normL2);
  //std::cout<<"L2 = "<<normL2<<std::endl;
  double dtmp;
  for(KeyPoint::iterator i=kp.begin();i!=kp.end();++i){
    dtmp=(((double)(*i))*512.0/normL2);
    if(dtmp>255){std::cerr<<(dtmp)<<std::endl;}
    (*i)=(unsigned char)dtmp;
  }
  //for(KeyPoint::const_iterator i=kp.begin();i!=kp.end();++i){std::cout<<(double)(*i)<<" ";}
  */
  for(KeyPoint::const_iterator i=kp.begin();i!=kp.end();++i){normL1=normL1+fabs((double)(*i));}
  //std::cout<<"L1 = "<<normL1<<std::endl;

  if(normL1<=0){return;}
  //Take the square root of each element in the SIFT vector. Then the vectors are L2-normalized
  double dtmp;
  for(KeyPoint::iterator i=kp.begin();i!=kp.end();++i){
    dtmp=(double)(*i); 
    dtmp=dtmp/normL1; 
    dtmp=sqrt(dtmp);
    dtmp=dtmp*512.0;
    if(dtmp>255){dtmp=255;}
    (*i)=(unsigned char)dtmp;
  }
}

void SIFT2RootSIFT(std::vector<KeyPoint> & vkp){
  for(std::vector<KeyPoint>::iterator i=vkp.begin();i!=vkp.end();++i){SIFT2RootSIFT((*i));}
}


//#include "getopt.h"
void Aide(std::ostream & fout, const std::string & adresse_exe){
  fout<<"Appariement : "<<std::endl;
  fout<<adresse_exe<<" ";
  fout<<"--kp1 adresse_data ";
  fout<<"--kp2 adresse_query ";
  fout<<"[--result adresse_result ] ";
  fout<<"[--filtrevoisinage (par defaut inactif)] ";
  fout<<"[--filtresigne (par defaut inactif)] ";
  fout<<"[--filtreappariementunique (par defaut inactif)] ";
  fout<<"[--filtredoublons (par defaut inactif)] ";
  fout<<"[--filtreratio (par defaut 0.6) ]";
  fout<<"[--maxptsavisiterkdtree (par defaut 200) ]";
  fout<<"[--pardalle (par defaut 0 = tout) ]";
  fout<<"[--rootsift (par defaut inactif) ]";
  fout<<"[--emprises adresse_emprises] ";
  fout<<"[--verbose] ";
  fout<<"[--sigmamin (pardefaut -1)] ";
  fout<<"[--sigmamax (pardefaut -1)] ";
  fout<<"[--octavemin (pardefaut -2)] ";
  fout<<"[--octavemax (pardefaut -2)] ";
  fout<<"[--nbdecimales (par defaut 4)] ";
  fout<<std::endl;
};


namespace MMVII
{



enum class eModeMatchSIFT
{
   ePair,   ///< TieP-SIFTMatch1Pair
   eOneIm,  ///< TieP-SIFTMatchOneIm
   eSet,    ///< TieP-SIFTMatch
   eNbVals
};

/* ================================== */
/*          cSiftIndex                */
/* ================================== */

/// Keypoints of a first image, with their kd-tree, built at the first matching and then reused
class cSiftIndex
{
     public :
        /// If aSplitSign, one kd-tree by sign, a point being matched only with points of its sign
        cSiftIndex(std::vector<KeyPoint> aVKp,bool aSplitSign) : mVKp (std::move(aVKp)), mSplitSign (aSplitSign) {}
        const std::vector<KeyPoint> & VKp() const {return mVKp;}
        /// Matching, with ratio test, of the points of aVQuery against the points of the index
        void Match(const std::vector<KeyPoint> & aVQuery,std::vector<unsigned int> & aVIdData,
                   std::vector<unsigned int> & aVIdQuery,double aRatio,int aMaxPtsVisit);
     private :
        /// kd-tree of a subset of mVKp
        struct cTree
        {
            std::unique_ptr<KDTree>   mTree;  ///< null if less than 2 points
            std::vector<unsigned int> mVId;   ///< index in mVKp of each point of the tree
        };
        void BuildTrees();

        std::vector<KeyPoint>   mVKp;
        bool                    mSplitSign;
        std::vector<cTree>      mVTree;     ///< 1 tree, or 2 indexed by the sign ; empty until first matching
};

void cSiftIndex::BuildTrees()
{
   mVTree.resize(mSplitSign ? 2 : 1);
   for(size_t aKP=0;aKP<mVKp.size();aKP++){
     mVTree[mSplitSign && mVKp[aKP].signe()].mVId.push_back(aKP);
   }
   for(auto & aTree : mVTree){
     if(aTree.mVId.size()<2){continue;} // ratio test needs 2 neighbours
     aTree.mTree = std::make_unique<KDTree>();
     aTree.mTree->set_size_dim(aTree.mVId.size(),mVKp.front().dim());
     for(const auto anId : aTree.mVId){aTree.mTree->add_data(mVKp[anId]);}
     aTree.mTree->construire_kdtree();
   }
}

void cSiftIndex::Match(const std::vector<KeyPoint> & aVQuery,std::vector<unsigned int> & aVIdData,
                       std::vector<unsigned int> & aVIdQuery,double aRatio,int aMaxPtsVisit)
{
   aVIdData.clear();
   aVIdQuery.clear();
   if(mVKp.size()<2 || aVQuery.empty()){return;} // ratio test needs 2 neighbours
   if(mVKp.front().dim()!=aVQuery.front().dim()){
     MMVII_UserError(eTyUEr::eUnClassedError,"SIFT descriptors of different dimensions");
   }
   if(mVTree.empty()){BuildTrees();}
   const double aRatio2=std::pow(aRatio,2.0); // distances of the kd-tree are squared
   std::vector<unsigned int> aVIdNN;
   std::vector<double> aVDist;
   for(size_t aKQ=0;aKQ<aVQuery.size();aKQ++){
     cTree & aTree = mVTree[mSplitSign && aVQuery[aKQ].signe()];
     if(!aTree.mTree){continue;}
     aTree.mTree->nppv(aVQuery[aKQ],2,aVIdNN,aVDist,aMaxPtsVisit,false);
     if(aVDist[0]<aRatio2*aVDist[1]){
       aVIdData.push_back(aTree.mVId[aVIdNN[0]]);
       aVIdQuery.push_back(aKQ);
     }
   }
}

/// Keypoints with a scale greater than aSigmaMin
static std::vector<KeyPoint> SelectSigma(const std::vector<KeyPoint> & aVKp,double aSigmaMin)
{
   std::vector<KeyPoint> aRes;
   for(const auto & aKp : aVKp){
     if(aKp.sigma()>aSigmaMin){aRes.push_back(aKp);}
   }
   return aRes;
}

/// Keypoints inside the footprint
static std::vector<KeyPoint> SelectFootprint(const std::vector<KeyPoint> & aVKp,TPolygone2D<double> & aFootprint)
{
   std::vector<KeyPoint> aRes;
   aRes.reserve(aVKp.size());
   for(const auto & aKp : aVKp){
     if(aFootprint.contient(aKp.x(),aKp.y())){aRes.push_back(aKp);}
   }
   return aRes;
}

/// Keypoints of a given sign (true = maxima of the DoG)
static std::vector<KeyPoint> SelectSign(const std::vector<KeyPoint> & aVKp,bool aSign)
{
   std::vector<KeyPoint> aRes;
   for(const auto & aKp : aVKp){
     if(aKp.signe()==aSign){aRes.push_back(aKp);}
   }
   return aRes;
}

/* ================================== */
/*          cAppli_MatchSIFT          */
/* ================================== */

class cAppli_MatchSIFT : public cMMVII_Appli
{
     public :
        cAppli_MatchSIFT(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec,eModeMatchSIFT aMode);
        int Exe() override;
        cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override ;
        cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override ;

     private :

        void GenerateMultTieP();
        void ReadKeys(const std::string & aNameIm,std::vector<KeyPoint> & aVKp) const; ///< Read a SIFT file, with the selection on scale
        void PrepareIm1(); ///< Read the points of mNameIm1 and make all that does not depend on the second image
        void MatchIm2(); ///< Match mNameIm2 with mNameIm1, save the tie points and add the report line
        ResultMEC<KeyPoint> ComputeMatch(); ///< Matching and filtering of mNameIm2 against mNameIm1
        int DoOneIm(); ///< Mode OneIm : all the pairs having mNameIm1 as first image

  int SaveTieP(const ResultMEC<KeyPoint> & aMec); ///< Save matches in DPTieP, even when empty, memorize their number
  int DoAllPairs(); ///< Mode Set : compute the list of pairs and call MatchSIFT on each, in parallel
  cPhotogrammetricProject mPhProj;
  size_t mNbMatch=0; ///< Number of matches saved by SaveTieP, for the report
  eModeMatchSIFT mMode;
  std::string mNameListIm2; ///< Mode OneIm : file of the images to match with mNameIm1
  std::string mIdReport; ///< Identifier of the CSV report
  std::unique_ptr<cSiftIndex> mIndexAll; ///< Points of image 1 (after the selections)
  std::unique_ptr<cSiftIndex> mIndexSFinal; ///< Points of image 1 for the final matching, when MulScale has a final value
  std::vector<std::unique_ptr<cSiftIndex>> mVIndexScale; ///< Points of image 1 for each preliminary matching of MulScale
  std::vector<std::unique_ptr<cSiftIndex>> mVIndexTile; ///< Points of image 1 in each tile, when TileSize>0
  bool mWithFootprints=false; ///< Was the file of footprints given
  TPolygone2D<double> mFootprintIm2; ///< Footprint of image 1 in image 2
  std::string mPatIm; ///< Mode Set : pattern to select images
  std::string mPairFile; ///< Mode Set : file of pairs
  int mNbSuccLines=0; ///< Mode Set : each image with the N next ones
  bool mCirc=true; ///< Mode Set : successive images are circular
  bool mAllPair=false; ///< Mode Set : all pairs
  bool mSkipDone=false; ///< Mode Set : do not recompute existing pairs
  std::string mNameIm1, mNameIm2; ///< Names of images, with mNameIm1 < mNameIm2 after swap
  bool m_usefiltrevoisinage=false;
  int m_neighiter=2; ///< Max number of passes of the neighbourhood filter
  bool m_usefiltresigne=false;
  eModeSignSIFT mModeSign=eModeSignSIFT::eSplited; ///< Use of the sign of extrema
  bool m_usefiltreappariementunique=false;
  bool m_usefiltredoublons=false;
  double m_filtreratio=0.6;
  int m_maxPtsAVisiterDansKDTree=200;
  std::string m_adresse_emprises_predicteur;
  bool m_verbose=false;
  bool m_rootsift=false;
  int m_tailledalle=0;
  double m_sigmamin=-1;
  double m_sigmamax=-1;
  double m_octavemin=-2;
  double m_octavemax=-2;
  bool   mGenTiepMul; ///< Do we merge the by/pair tie-points in multiple tie points
  std::vector<double> mMulScale; ///< [S0,Nb0,S1,Nb1,...{,SFinal}], see MulScale option
  bool mGenerateResult;
};

cCollecSpecArg2007 & cAppli_MatchSIFT::ArgObl(cCollecSpecArg2007 & anArgObl)
{
   if(mMode!=eModeMatchSIFT::eSet){
     anArgObl <<   Arg2007(mNameIm1,"Name of first image",{eTA2007::FileImage});
   }
   if(mMode==eModeMatchSIFT::ePair){
     anArgObl <<   Arg2007(mNameIm2,"Name of second image",{eTA2007::FileImage});
   }
   if(mMode==eModeMatchSIFT::eOneIm){
     anArgObl <<   Arg2007(mNameListIm2,"File of the images to match with the first one");
   }
   anArgObl
     <<   mPhProj.DPSiftKey().ArgDirInMand()
     <<   mPhProj.DPTieP().ArgDirOutMand()
     //<<   Arg2007(mNameIn,"Name of input file",{{eTA2007::MPatFile,"0"},eTA2007::FileImage})
   //          <<   Arg2007(mScale,"Scaling factor",{})
   ;
  return anArgObl;
}

cCollecSpecArg2007 & cAppli_MatchSIFT::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
  
  anArgOpt
    << AOpt2007(m_usefiltrevoisinage,"NeighFilter","Use neighbourhood filter",{eTA2007::HDV})
    << AOpt2007(m_neighiter,"NeighIter","Max number of iterations of the neighbourhood filter (stops when stable)",{eTA2007::HDV})
    << AOpt2007(m_usefiltresigne,"SignFilter","Use filter on sign of extrema",{eTA2007::HDV})
    << AOpt2007(mModeSign,"ModeSign","Use of the sign of extrema : all together, split by sign, or only one sign",{eTA2007::HDV})
    << AOpt2007(m_usefiltreappariementunique,"UniqueFilter","Use filter of unique matching",{eTA2007::HDV})
    << AOpt2007(m_usefiltredoublons,"FilterDup","Only suppress duplicates",{eTA2007::HDV})
    << AOpt2007(m_filtreratio,"RatioFilter","Ratio of distances for Lowe test",{eTA2007::HDV})
    << AOpt2007(m_maxPtsAVisiterDansKDTree,"MaxPtsVisit","Max number of points visited in kd-tree",{eTA2007::HDV})
    << AOpt2007(m_tailledalle,"TileSize","Size of tiles for matching, 0 = all",{eTA2007::HDV})
    << AOpt2007(m_rootsift,"RootSift","Use RootSIFT",{eTA2007::HDV})
    << AOpt2007(m_adresse_emprises_predicteur,"Footprints","File of predicted footprints",{eTA2007::HDV})
    << AOpt2007(m_verbose,"Verbose","Verbose",{eTA2007::HDV})
    << AOpt2007(m_sigmamin,"SigmaMin","Sigma min",{eTA2007::HDV})
    << AOpt2007(m_sigmamax,"SigmaMax","Sigma max",{eTA2007::HDV})
    << AOpt2007(m_octavemin,"OctaveMin","Octave min",{eTA2007::HDV})
    << AOpt2007(m_octavemax,"OctaveMax","Octave max",{eTA2007::HDV})


    << AOpt2007(mMulScale,"MulScale","[S0,Nb0,S1,Nb1...] : stop (empty result) if less than Nbk matches with sigma>Sk; if odd size, last value is min sigma of final matching")
    ;
  if(mMode==eModeMatchSIFT::eSet){
    anArgOpt
      << cHeaderSectionArg("Selection of pairs (union of the selections)")
      << AOpt2007(mPatIm,"Pattern","Pattern to select images among those having a SIFT file",{eTA2007::HDV})
      << AOpt2007(mPairFile,"PairFile","File of pairs of images (same format as Names_AllPairs)",{eTA2007::HDV})
      << AOpt2007(mNbSuccLines,"NbSuccLines","Each image with the N next ones (order of names)",{eTA2007::HDV})
      << AOpt2007(mCirc,"Circ","Successive images are circular",{eTA2007::HDV})
      << AOpt2007(mAllPair,"AllPair","All pairs",{eTA2007::HDV})
      << AOpt2007(mSkipDone,"SkipDone","Do not recompute pairs whose result already exists",{eTA2007::HDV})
      << AOpt2007(mGenTiepMul,"GenTiePMul","Do we merge result in multipe tie points",{eTA2007::HDV})

    ;
  }
  
  

   return anArgOpt;
}



  
int cAppli_MatchSIFT::SaveTieP(const ResultMEC<KeyPoint> & aMec)
{
  mNbMatch=aMec.size();
  cSetHomogCpleIm aSetH;
  for(unsigned int n=0;n<aMec.size();n++){
    aSetH.Add(cHomogCpleIm(cPt2dr(aMec.pt1(n).x(),aMec.pt1(n).y()),cPt2dr(aMec.pt2(n).x(),aMec.pt2(n).y())));
  }
  mPhProj.SaveHomol(aSetH,mNameIm1,mNameIm2);
  return EXIT_SUCCESS;
}

int cAppli_MatchSIFT::DoAllPairs()
{
  const std::vector<std::string> aVNameIm0=mPhProj.NamesImWithSiftKeyIn();
  std::vector<std::string> aVNameIm;
  for(const auto & aName : aVNameIm0){
    if(MatchRegex(aName,mPatIm)){aVNameIm.push_back(aName);}
  }
  const size_t aNbIm=aVNameIm.size();
  if(aNbIm<2){MMVII_UserError(eTyUEr::eBadOptParam,"Less than 2 images with a SIFT file in "+mPhProj.DPSiftKey().FullDirIn());}
  if(mPairFile.empty() && !mAllPair && mNbSuccLines<=0){
    MMVII_UserError(eTyUEr::eBadOptParam,"No selection of pairs, use at least one of PairFile, NbSuccLines, AllPair");
  }

  //Un tNameRel ne contient pas de doublon et ordonne chaque paire (Im1<Im2)
  tNameRel aRel;
  const std::set<std::string> aSetIm(aVNameIm.begin(),aVNameIm.end());
  if(!mPairFile.empty()){
    tNameRel aRelFile=RelNameFromFile(mPairFile);
    std::vector<const tNamePair *> aVPairFile;
    aRelFile.PutInVect(aVPairFile,true);
    int aNbIgnored=0;
    for(const auto * aPair : aVPairFile){
      if(aPair->V1()!=aPair->V2() && aSetIm.count(aPair->V1()) && aSetIm.count(aPair->V2())){aRel.Add(*aPair);}
      else{aNbIgnored++;}
    }
    if(aNbIgnored){StdOut()<<"Warning : "<<aNbIgnored<<" pairs of "<<mPairFile<<" ignored (same image, or no SIFT file or not in pattern)"<<std::endl;}
  }
  if(mAllPair){
    for(size_t aK1=0;aK1<aNbIm;aK1++){
      for(size_t aK2=aK1+1;aK2<aNbIm;aK2++){aRel.Add(tNamePair(aVNameIm[aK1],aVNameIm[aK2]));}
    }
  }
  for(int aD=1;aD<=mNbSuccLines;aD++){
    for(size_t aK1=0;aK1<aNbIm;aK1++){
      size_t aK2=aK1+aD;
      if(mCirc){aK2=aK2%aNbIm;}
      else if(aK2>=aNbIm){break;}
      if(aK2!=aK1){aRel.Add(tNamePair(aVNameIm[aK1],aVNameIm[aK2]));}
    }
  }

  std::vector<const tNamePair *> aVPairs;
  aRel.PutInVect(aVPairs,true);

  //Options of MatchSIFT : those after the 2 mandatory args, except those of selection of pairs
  const std::set<std::string> aSetOptSel{"Pattern","PairFile","NbSuccLines","Circ","AllPair","SkipDone","GenTiePMul"};
  std::map<std::string,std::vector<std::string>> aMapIm1; //first image -> second images
  int aNbSkip=0;
  int aNbToDo=0;
  for(const auto * aPair : aVPairs){
    const std::string & aIm1=aPair->V1();
    const std::string & aIm2=aPair->V2();
    if(mSkipDone && ExistFile(mPhProj.DPTieP().FullDirOut()+aIm1+StringDirSeparator()+aIm2+"."+mPhProj.VectNameDefSerial())){
      aNbSkip++;
      continue;
    }
    aMapIm1[aIm1].push_back(aIm2);
    aNbToDo++;
  }

  //One list file by first image, in a folder specific of the output, so that two computations do not collide
  const std::string aDirList=DirTmpOfCmd()+mPhProj.DPTieP().DirOut()+StringDirSeparator();
  CreateDirectories(aDirList);

  std::list<cParamCallSys> aListCom;
  for(const auto & [aIm1,aVIm2] : aMapIm1){
    //All the directories of tie points are created before the parallel computation
    CreateDirectories(mPhProj.DPTieP().FullDirOut()+aIm1+StringDirSeparator());
    tNameSet aSetIm2;
    for(const auto & aIm2 : aVIm2){aSetIm2.Add(aIm2);}
    const std::string aNameList=aDirList+aIm1+".xml";
    SaveInFile(aSetIm2,aNameList);

    cParamCallSys aParam(cMMVII_Appli::FullBin(),TheSpecMatchSIFTOneIm.Name(),aIm1);
    aParam.AddArgs(aNameList);
    for(size_t aKP=2;aKP<mArgv.size();aKP++){
      const std::string & aArg=mArgv[aKP];
      if((aKP>=4) && aSetOptSel.count(aArg.substr(0,aArg.find('=')))){continue;}
      aParam.AddArgs(aArg);
    }
    aParam.AddArgs(GIP_LevCall + "=" + ToStr(mLevelCall+1));
    aParam.AddArgs(GIP_KthCall + "=" + ToStr(aListCom.size()));
    aListCom.push_back(aParam);
  }

  StdOut()<<aNbIm<<" images, "<<aVPairs.size()<<" pairs, "<<aNbSkip<<" already done, "<<aNbToDo<<" to compute"<<std::endl;
  SetNbCallReport(aListCom.size());
  if(ExeComParal(aListCom,OutIsNone())==EXIT_SUCCESS){RemoveRecurs(aDirList,false,false);}
  return EXIT_SUCCESS;
}


void cAppli_MatchSIFT::ReadKeys(const std::string & aNameIm,std::vector<KeyPoint> & aVKp) const
{
  const std::string aNameKey=mPhProj.NameSiftKeyIn(aNameIm);
  if(!ExistFile(aNameKey)){MMVII_UserError(eTyUEr::eOpenFile,"Cannot find SIFT file "+aNameKey+", run SIFT first");}

  double sigmamin=m_sigmamin;//-1;
  double sigmamax=m_sigmamax;//-1;
  double octavemin=m_octavemin;//-2;
  double octavemax=m_octavemax;//-2;

  bool selectionselonscale=false;
  if(octavemin!=-2){sigmamin=1.6*std::pow(2.0,(double)octavemin);}
  if(octavemax!=-2){sigmamax=1.6*std::pow(2.0,(double)(octavemax+1.0));}
  if(sigmamax>0){selectionselonscale=true;}else{sigmamax=10000000000;}
  if(sigmamin>0){selectionselonscale=true;}

  //--------------------------------------
  //Lecture des points d'interet
  if(m_verbose)StdOut()<<"Lecture des points de "<<aNameIm<<"..."<<std::flush;
  const bool aOk = selectionselonscale ? OutilsIOKeyPoint::ChargerKeyBin(aNameKey,aVKp,sigmamin,sigmamax)
                                       : OutilsIOKeyPoint::ChargerKeyBin(aNameKey,aVKp);
  if(!aOk){MMVII_UserError(eTyUEr::eOpenFile,"Cannot read SIFT file");}
  if(mModeSign==eModeSignSIFT::eOnlyMax){aVKp=SelectSign(aVKp,true);}
  if(mModeSign==eModeSignSIFT::eOnlyMin){aVKp=SelectSign(aVKp,false);}
  if(m_verbose)StdOut()<<"OK"<<std::endl<<std::flush;
}

void cAppli_MatchSIFT::PrepareIm1()
{
  std::vector<KeyPoint> kpdata;
  ReadKeys(mNameIm1,kpdata);

  //--------------------------------------
  //Lecture des emprises (A faire en binaire par la suite ???) et selection des points
  if(!m_adresse_emprises_predicteur.empty()){
    TPolygone2D<double> emprise_query_dans_data;
    mWithFootprints=EmprisesClicheCliche::LectureEmprisesTexte(m_adresse_emprises_predicteur,emprise_query_dans_data,mFootprintIm2);
    if(!mWithFootprints){MMVII_UserError(eTyUEr::eOpenFile,"Cannot read footprints file "+m_adresse_emprises_predicteur);}
    //Selection des points data situes dans l'emprise
    if(m_verbose)StdOut()<<"Selection des points data appartenant a l'emprise..."<<std::endl;
    kpdata=SelectFootprint(kpdata,emprise_query_dans_data);
  }else{if(m_verbose)StdOut()<<"Pas d'emprise..."<<std::endl;}

  //rootsift
  if(m_rootsift){
    if(m_verbose){StdOut()<<"Preparation Rootsift."<<std::endl;}
    SIFT2RootSIFT(kpdata);
  }

  const bool aSplitSign = (mModeSign==eModeSignSIFT::eSplited);
  mVIndexScale.clear();
  for(size_t aK=0;aK+1<mMulScale.size();aK+=2){
    mVIndexScale.push_back(std::make_unique<cSiftIndex>(SelectSigma(kpdata,mMulScale[aK]),aSplitSign));
  }
  if(mMulScale.size()%2==1){mIndexSFinal=std::make_unique<cSiftIndex>(SelectSigma(kpdata,mMulScale.back()),aSplitSign);}
  mIndexAll=std::make_unique<cSiftIndex>(std::move(kpdata),aSplitSign);

  //Tiles of image 1, on the points used by the final matching
  mVIndexTile.clear();
  const std::vector<KeyPoint> & aVData = mIndexSFinal ? mIndexSFinal->VKp() : mIndexAll->VKp();
  const int tailledalle=m_tailledalle;//0;
  if(tailledalle<1 || aVData.empty()){return;}

  //Il faut commencer par calculer l'emprise des points data...
  double Xmin=aVData.front().x();
  double Ymin=aVData.front().y();
  double Xmax=Xmin;
  double Ymax=Ymin;
  for(std::vector<KeyPoint>::const_iterator it=aVData.begin();it!=aVData.end();++it){
    if((*it).X()<Xmin){Xmin=(*it).X();}else if((*it).X()>Xmax){Xmax=(*it).X();}
    if((*it).Y()<Ymin){Ymin=(*it).Y();}else if((*it).Y()>Ymax){Ymax=(*it).Y();}
  }
  if(m_verbose){StdOut()<<"("<<Xmin<<";"<<Ymin<<") -> ("<<Xmax<<";"<<Ymax<<")"<<std::endl;}
  //if(emprise_query_dans_data.contient((*it).x(),(*it).y())) kptmp.push_back(*it);
  double dX=Xmax-Xmin;
  double dY=Ymax-Ymin;
  if(m_verbose){StdOut()<<dX/tailledalle<<" x "<<dY/tailledalle<<" dalles"<<std::endl;}
  for(double X0=Xmin;X0<=Xmax;X0=X0+tailledalle){
    double X1=X0+tailledalle;
    for(double Y0=Ymin;Y0<=Ymax;Y0=Y0+tailledalle){
      double Y1=Y0+tailledalle;
      if(m_verbose){StdOut()<<" Dalle : ("<<X0<<";"<<Y0<<") -> ("<<X1<<";"<<Y1<<")"<<std::endl;}
      std::vector<KeyPoint> kpdatatmp;
      for(std::vector<KeyPoint>::const_iterator it=aVData.begin();it!=aVData.end();++it){
        if((*it).X()<X0){continue;}
        if((*it).X()>=X1){continue;}
        if((*it).Y()<Y0){continue;}
        if((*it).Y()>=Y1){continue;}
        kpdatatmp.push_back((*it));
      }
      if(m_verbose){StdOut()<<" "<<kpdatatmp.size()<<" points data"<<std::endl;}
      mVIndexTile.push_back(std::make_unique<cSiftIndex>(std::move(kpdatatmp),aSplitSign));
    }
  }
}

ResultMEC<KeyPoint> cAppli_MatchSIFT::ComputeMatch()
{
  std::vector<KeyPoint> kpquery;
  ReadKeys(mNameIm2,kpquery);

  if(mIndexAll->VKp().empty() || kpquery.empty()){
    if(m_verbose)StdOut()<<"No point in a SIFT file"<<std::endl;
    return ResultMEC<KeyPoint>();
  }

  if(mWithFootprints){
    //Selection des points query situes dans l'emprise
    if(m_verbose)StdOut()<<"Selection des points query appartenant a l'emprise..."<<std::endl;
    kpquery=SelectFootprint(kpquery,mFootprintIm2);
    if(kpquery.empty()){if(m_verbose){StdOut()<<"Pas assez de points query"<<std::endl;} return ResultMEC<KeyPoint>();}
  }

  //rootsift
  if(m_rootsift){SIFT2RootSIFT(kpquery);}

  std::vector<unsigned int> iddata_app, idquery_app;

  //Multi-scale : quick matchings on the biggest points, to reject early the pairs without enough matches
  if(!mMulScale.empty()){
    for(size_t aK=0;aK+1<mMulScale.size();aK+=2){
      cSiftIndex & aIndex=*mVIndexScale.at(aK/2);
      const std::vector<KeyPoint> aVQuery=SelectSigma(kpquery,mMulScale[aK]);
      aIndex.Match(aVQuery,iddata_app,idquery_app,m_filtreratio,m_maxPtsAVisiterDansKDTree);
      if(m_verbose){StdOut()<<"Sigma>"<<mMulScale[aK]<<" : "<<aIndex.VKp().size()<<"/"<<aVQuery.size()<<" points, "<<iddata_app.size()<<" matches"<<std::endl;}
      if(static_cast<double>(iddata_app.size())<mMulScale[aK+1]){return ResultMEC<KeyPoint>();}
    }
    if(mMulScale.size()%2==1){
      kpquery=SelectSigma(kpquery,mMulScale.back());
      if(mIndexSFinal->VKp().empty() || kpquery.empty()){return ResultMEC<KeyPoint>();}
    }
  }

  ResultMEC<KeyPoint> mec;

  //------------------------------------------------
  //Appariement
  const auto aMatch=[this,&mec,&kpquery,&iddata_app,&idquery_app](cSiftIndex & aIndex)
  {
    aIndex.Match(kpquery,iddata_app,idquery_app,m_filtreratio,m_maxPtsAVisiterDansKDTree);
    //On recupere uniquement les points 2D
    for(size_t n=0;n<idquery_app.size();n++){
      mec.pts1().push_back(aIndex.VKp()[iddata_app[n]].sansdesc());//.xy();
      mec.pts2().push_back(kpquery[idquery_app[n]].sansdesc());//.xy();
    }
  };

  if(m_tailledalle<1){
    aMatch(mIndexSFinal ? *mIndexSFinal : *mIndexAll);
  }else{
    for(auto & aIndexTile : mVIndexTile){aMatch(*aIndexTile);}
  }
  if(m_verbose)StdOut()<<mec.card()<<" points apparies."<<std::endl;

  //------------------------------------------------
  //FiltrageSigne (au cas ou)
  if(m_usefiltresigne){
    int aCardBefore = mec.card();
    if(m_verbose)StdOut()<<"Filtre signe :"<<std::endl;
    FiltreSigne filtresigne;
    filtresigne.filtre(mec.pts1(),mec.pts2());
    if(m_verbose)StdOut() << "Signe=" << aCardBefore << " => " <<mec.card()<<" points apparies."<<std::endl;
  }
  
  //------------------------------------------------
  //FiltrageVoisinage (au cas ou)
  if(m_usefiltrevoisinage){
    if(m_verbose)StdOut()<<"Filtre voisinage :"<<std::endl;
    FiltreVoisinage filtrevoisinage;
    filtrevoisinage.filtre(mec.pts1(),mec.pts2(),m_neighiter);
    if(m_verbose)StdOut()<<mec.card()<<" points apparies."<<std::endl;
  }

  //------------------------------------------------
  //FiltrageAppariementUnique (au cas ou)
  if(m_usefiltreappariementunique){
    if(m_verbose)StdOut()<<"Filtre appariement unique :"<<std::endl;
    FiltreAppariementUnique filtreappariementunique(true);
    filtreappariementunique.filtre(mec.pts1(),mec.pts2()); 
    if(m_verbose)StdOut()<<mec.card()<<" points apparies."<<std::endl;
  }else if(m_usefiltredoublons){//simple filtrage des doublons dans ce cas...
    FiltreAppariementUnique::FiltrageDoublons(mec.pts1(),mec.pts2());
    if(m_verbose)StdOut()<<mec.card()<<" points apparies."<<std::endl;
  }

  return mec;
}

void cAppli_MatchSIFT::MatchIm2()
{
   const double aT0=SecFromT0();
   SaveTieP(ComputeMatch());
   AddOneReportCSV(mIdReport,{mNameIm1,mNameIm2,ToStr(mNbMatch),ToStr(SecFromT0()-aT0)});
}

int cAppli_MatchSIFT::DoOneIm()
{
  if(!ExistFile(mNameListIm2)){MMVII_UserError(eTyUEr::eOpenFile,"Cannot find the file of images "+mNameListIm2);}
  std::vector<std::string> aVNameIm2=ToVect(SetNameFromFile(mNameListIm2,2));
  std::sort(aVNameIm2.begin(),aVNameIm2.end());
  //Convention MMVII : toujours Im1 < Im2
  for(const auto & aName : aVNameIm2){
    if(aName<=mNameIm1){MMVII_UserError(eTyUEr::eBadOptParam,"Image "+aName+" must be after "+mNameIm1+" in the order of names");}
  }

  PrepareIm1();
  for(const auto & aName : aVNameIm2){
    mNameIm2=aName;
    MatchIm2();
  }
  return EXIT_SUCCESS;
}


void cAppli_MatchSIFT::GenerateMultTieP()
{
    if (mGenerateResult)
    {
       cParamCallSys aParam(TheSpec_ToTiePMul,true);
       aParam.AddArgs(MMVII_NONE);  // key worfd to extract all name with TieP
       aParam.AddArgs(mPhProj.DPTieP().DirOut());
       if (OutIsNone()) aParam.AddNoMsg();   // silent caller (bench): silent child too
       aParam.Execute(true);
    }
}


int cAppli_MatchSIFT::Exe()
{
  //  Need to SetMode and Pair mode write at the same place
  //  if(LevelCall()>0){SetReportCmdName(TheSpecMatchSIFTSet.Name());}
   mGenerateResult = mPhProj.DPTieP().DirOut() != MMVII_NONE;
   SetReportCmdName(TheSpecMatchSIFTSet.Name());
   SetReportSubDir(mPhProj.DPTieP().DirOut());

   mIdReport="Match_"+mPhProj.DPTieP().DirOut();
   InitReportCSV(mIdReport,"csv",true,{"Im1","Im2","NbPts","Time"});

   mPhProj.FinishInit();
   if(m_neighiter<1){MMVII_UserError(eTyUEr::eBadOptParam,"NeighIter must be at least 1");}
   // Only at first level, so that the sub-processes do not repeat it
   if(m_usefiltresigne && (mModeSign!=eModeSignSIFT::eMixed) && (LevelCall()==0)){
     MMVII_USER_WARNING("SignFilter is useless when ModeSign is not Mixed");
   }

   int aResult = EXIT_SUCCESS;
   if(mMode==eModeMatchSIFT::eSet){
     aResult = DoAllPairs();
   }else if(mMode==eModeMatchSIFT::eOneIm){
     aResult = DoOneIm();
   }else{
     //Convention MMVII : toujours Im1 < Im2
     if(mNameIm1==mNameIm2){MMVII_UserError(eTyUEr::eBadOptParam,"The two images must be different");}
     if(mNameIm1>mNameIm2){std::swap(mNameIm1,mNameIm2);}
     PrepareIm1();
     MatchIm2();
   }

   if ((aResult==EXIT_SUCCESS) && (LevelCall()==0) && (mGenTiepMul))
   {
       GenerateMultTieP();
   }
   return aResult;
}

  cAppli_MatchSIFT:: cAppli_MatchSIFT(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli & aSpec,eModeMatchSIFT aMode):
    cMMVII_Appli (aVArgs,aSpec),
    mPhProj(*this),
    mMode(aMode),
    m_usefiltrevoisinage(false),
    m_usefiltresigne(false),
    m_usefiltreappariementunique(false),
    m_usefiltredoublons(false),
    m_filtreratio(0.6),
    m_maxPtsAVisiterDansKDTree(200),
    m_adresse_emprises_predicteur(""),
    m_verbose(false),
    m_rootsift(false),
    m_tailledalle(0),
    m_sigmamin(-1),
    m_sigmamax(-1),
    m_octavemin(-2),
    m_octavemax(-2),
    mGenTiepMul  (aMode==eModeMatchSIFT::eSet),
    mGenerateResult (true)

{
}

  //====================  Appli MatchSIFT SPEC =======================================================
  
tMMVII_UnikPApli Alloc_MatchSIFT(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli & aSpec)
{
   return tMMVII_UnikPApli(new cAppli_MatchSIFT(aVArgs,aSpec,eModeMatchSIFT::ePair));
}

tMMVII_UnikPApli Alloc_MatchSIFTSet(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli & aSpec)
{
   return tMMVII_UnikPApli(new cAppli_MatchSIFT(aVArgs,aSpec,eModeMatchSIFT::eSet));
}

tMMVII_UnikPApli Alloc_MatchSIFTOneIm(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli & aSpec)
{
   return tMMVII_UnikPApli(new cAppli_MatchSIFT(aVArgs,aSpec,eModeMatchSIFT::eOneIm));
}

  //Descripteur pour faire connaitre la classe au reste de 2007
cSpecMMVII_Appli  TheSpecMatchSIFT
(
     "TieP-SIFTMatch1Pair",
     Alloc_MatchSIFT,
     "Match SIFT keypoints for 1 pair (internal use essentially)",
     {eApF::TieP},
     {eApDT::Image},
     {eApDT::TieP},
      __FILE__
);

cSpecMMVII_Appli  TheSpecMatchSIFTOneIm
(
     "TieP-SIFTMatchOneIm",
     Alloc_MatchSIFTOneIm,
     "Match SIFT keypoints of all the pairs having the same first image (internal use essentially)",
     {eApF::TieP},
     {eApDT::Image},
     {eApDT::TieP},
      __FILE__
);

cSpecMMVII_Appli  TheSpecMatchSIFTSet
(
     "TieP-SIFTMatch",
     Alloc_MatchSIFTSet,
     "Match SIFT keypoints of a set of pairs of images, in parallel (calls TieP-SIFTMatchOneIm)",
     {eApF::TieP},
     {eApDT::Image},
     {eApDT::TieP},
      __FILE__
);



};
