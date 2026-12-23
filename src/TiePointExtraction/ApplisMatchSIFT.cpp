#include "MMVII_DeclareCste.h"
#include "MMVII_Tpl_Images.h"
#include "MMVII_Sensor.h"
#include "MMVII_MeasuresIm.h"
#include "MMVII_DeclareAllCmd.h"
#include <set>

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



class cAppli_MatchSIFT : public cMMVII_Appli
{
     public :
        cAppli_MatchSIFT(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec,bool aIsSet);
        int Exe() override;
        cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override ;
        cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override ;

     private :

        void GenerateMultTieP();
        int ExeVectorKP(std::vector<KeyPoint>& kpdata, std::vector<KeyPoint> & kpquery);

  int SaveTieP(const ResultMEC<KeyPoint> & aMec); ///< Save matches in DPTieP, even when empty, memorize their number
  int DoAllPairs(); ///< Mode Set : compute the list of pairs and call MatchSIFT on each, in parallel
  cPhotogrammetricProject mPhProj;
  size_t mNbMatch=0; ///< Number of matches saved by SaveTieP, for the report
  bool mIsSet; ///< true for MatchSIFTSet, false for MatchSIFT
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
  bool   mGenTiepMul = true; ///< Do we merge the by/pair tie-points in multiple tie points
  std::vector<double> mMulScale; ///< [S0,Nb0,S1,Nb1,...{,SFinal}], see MulScale option
};

cCollecSpecArg2007 & cAppli_MatchSIFT::ArgObl(cCollecSpecArg2007 & anArgObl)
{
   if(!mIsSet){
     anArgObl
       <<   Arg2007(mNameIm1,"Name of first image",{eTA2007::FileImage})
       <<   Arg2007(mNameIm2,"Name of second image",{eTA2007::FileImage})
     ;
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
    << AOpt2007(mGenTiepMul,"GenTiePMul","Do we merge result in multipe tie points",{eTA2007::HDV})


    << AOpt2007(mMulScale,"MulScale","[S0,Nb0,S1,Nb1...] : stop (empty result) if less than Nbk matches with sigma>Sk; if odd size, last value is min sigma of final matching")
    ;
  if(mIsSet){
    anArgOpt
      << cHeaderSectionArg("Selection of pairs (union of the selections)")
      << AOpt2007(mPatIm,"Pattern","Pattern to select images among those having a SIFT file",{eTA2007::HDV})
      << AOpt2007(mPairFile,"PairFile","File of pairs of images (same format as Names_AllPairs)",{eTA2007::HDV})
      << AOpt2007(mNbSuccLines,"NbSuccLines","Each image with the N next ones (order of names)",{eTA2007::HDV})
      << AOpt2007(mCirc,"Circ","Successive images are circular",{eTA2007::HDV})
      << AOpt2007(mAllPair,"AllPair","All pairs",{eTA2007::HDV})
      << AOpt2007(mSkipDone,"SkipDone","Do not recompute pairs whose result already exists",{eTA2007::HDV})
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
  const std::set<std::string> aSetOptSel{"Pattern","PairFile","NbSuccLines","Circ","AllPair","SkipDone"};
  std::list<cParamCallSys> aListCom;
  int aNbSkip=0;
  for(const auto * aPair : aVPairs){
    const std::string & aIm1=aPair->V1();
    const std::string & aIm2=aPair->V2();
    if(mSkipDone && ExistFile(mPhProj.DPTieP().FullDirOut()+aIm1+StringDirSeparator()+aIm2+"."+mPhProj.VectNameDefSerial())){
      aNbSkip++;
      continue;
    }
    cParamCallSys aParam(cMMVII_Appli::FullBin(),TheSpecMatchSIFT.Name(),aIm1);
    aParam.AddArgs(aIm2);
    for(size_t aKP=2;aKP<mArgv.size();aKP++){
      const std::string & aArg=mArgv[aKP];
      if((aKP>=4) && aSetOptSel.count(aArg.substr(0,aArg.find('=')))){continue;}
      aParam.AddArgs(aArg);
    }
    aParam.AddArgs(GIP_LevCall + "=" + ToStr(mLevelCall+1));
    aParam.AddArgs(GIP_KthCall + "=" + ToStr(aListCom.size()));
    aListCom.push_back(aParam);
  }

  StdOut()<<aNbIm<<" images, "<<aVPairs.size()<<" pairs, "<<aNbSkip<<" already done, "<<aListCom.size()<<" to compute"<<std::endl;
  SetNbCallReport(aListCom.size());
  ExeComParal(aListCom,OutIsNone());
  return EXIT_SUCCESS;
}


int cAppli_MatchSIFT::ExeVectorKP(std::vector<KeyPoint>& kpdata, std::vector<KeyPoint> & kpquery)
{
  //  std::cout<<"ici0 "<<mNameIn<<std::endl;
  /*
  if (RunMultiSet(0,0))
   {
       return ResultMultiSet();
   }
  */
  // std::cout<<"ici1 "<<mNameIn<<std::endl;
  //std::cout<<"ici1 "<<mNameOut<<std::endl;
  mPhProj.FinishInit();
  if(m_neighiter<1){MMVII_UserError(eTyUEr::eBadOptParam,"NeighIter must be at least 1");}

  if(mIsSet){return DoAllPairs();}

  //Convention MMVII : toujours Im1 < Im2
  if(mNameIm1==mNameIm2){MMVII_UserError(eTyUEr::eBadOptParam,"The two images must be different");}
  if(mNameIm1>mNameIm2){std::swap(mNameIm1,mNameIm2);}
  const std::string aNameKey1=mPhProj.NameSiftKeyIn(mNameIm1);
  const std::string aNameKey2=mPhProj.NameSiftKeyIn(mNameIm2);
  for(const auto & aNameKey : {aNameKey1,aNameKey2}){
    if(!ExistFile(aNameKey)){MMVII_UserError(eTyUEr::eOpenFile,"Cannot find SIFT file "+aNameKey+", run SIFT first");}
  }

  bool usefiltrevoisinage=m_usefiltrevoisinage;//false;
  bool usefiltresigne=m_usefiltresigne;//false;
  bool usefiltreappariementunique=m_usefiltreappariementunique;//false;
  bool usefiltredoublons=m_usefiltredoublons;//false;
  double filtreratio=m_filtreratio;//0.6;
  int maxPtsAVisiterDansKDTree=m_maxPtsAVisiterDansKDTree;//200;
  stringpp adresse_emprises_predicteur=m_adresse_emprises_predicteur;
  bool verbose=m_verbose;//false;
  bool rootsift=m_rootsift;//false;
  int tailledalle=m_tailledalle;//0;
  double sigmamin=m_sigmamin;//-1;
  double sigmamax=m_sigmamax;//-1;
  double octavemin=m_octavemin;//-2;
  double octavemax=m_octavemax;//-2;

  bool selectionselonscale=false;
  if(octavemin!=-2){sigmamin=1.6*std::pow(2.0,(double)octavemin);}
  if(octavemax!=-2){sigmamax=1.6*std::pow(2.0,(double)(octavemax+1.0));}
  if(sigmamax>0){selectionselonscale=true;}else{sigmamax=10000000000;}
  if(sigmamin>0){selectionselonscale=true;}
    

  //----------------------------------------
  //Debut des traitements

  //--------------------------------------
  //Lecture des points d'interet
  if(verbose)StdOut()<<"Lecture des points data..."<<std::flush;
  // std::vector<KeyPoint> kpdata,kpquery;
  if(!selectionselonscale){
    if(!OutilsIOKeyPoint::ChargerKeyBin(aNameKey1,kpdata)){MMVII_UserError(eTyUEr::eOpenFile,"Cannot read SIFT file");}
    if(verbose)StdOut()<<"OK"<<std::endl<<"Lecture des points query..."<<std::flush;
    if(!OutilsIOKeyPoint::ChargerKeyBin(aNameKey2,kpquery)){MMVII_UserError(eTyUEr::eOpenFile,"Cannot read SIFT file");}
    if(verbose)StdOut()<<"OK"<<std::endl<<std::flush;
  }else{
    if(!OutilsIOKeyPoint::ChargerKeyBin(aNameKey1,kpdata,sigmamin,sigmamax)){MMVII_UserError(eTyUEr::eOpenFile,"Cannot read SIFT file");}
    if(verbose)StdOut()<<"OK"<<std::endl<<"Lecture des points query..."<<std::flush;
    if(!OutilsIOKeyPoint::ChargerKeyBin(aNameKey2,kpquery,sigmamin,sigmamax)){MMVII_UserError(eTyUEr::eOpenFile,"Cannot read SIFT file");}
    if(verbose)StdOut()<<"OK"<<std::endl<<std::flush;
  }

  if(kpdata.empty() || kpquery.empty()){
    if(verbose)StdOut()<<"No point in a SIFT file"<<std::endl;
    return SaveTieP(ResultMEC<KeyPoint>());
  }

  //--------------------------------------
  //Lecture des emprises (A faire en binaire par la suite ???) et selection des points
  TPolygone2D<double> emprise_query_dans_data,emprise_data_dans_query;
  bool aEmpOk=false;
  if(!adresse_emprises_predicteur.empty()){
    aEmpOk=EmprisesClicheCliche::LectureEmprisesTexte(adresse_emprises_predicteur,emprise_query_dans_data,emprise_data_dans_query);
    if(!aEmpOk){MMVII_UserError(eTyUEr::eOpenFile,"Cannot read footprints file "+m_adresse_emprises_predicteur);}
  }
  if(aEmpOk){
    //Selection des points data situes dans l'emprise
    if(verbose)StdOut()<<"Selection des points data appartenant a l'emprise..."<<std::flush;
    std::vector<KeyPoint> kptmp;
    kptmp.reserve(kpdata.size());
    for(std::vector<KeyPoint>::const_iterator it=kpdata.begin();it!=kpdata.end();++it){
      if(emprise_query_dans_data.contient((*it).x(),(*it).y())) kptmp.push_back(*it);
    }
    if(kptmp.empty()){if(verbose){StdOut()<<"Pas assez de points data"<<std::endl;} return SaveTieP(ResultMEC<KeyPoint>());}
    kpdata=kptmp;

    //Selection des points query situes dans l'emprise
    if(verbose)StdOut()<<"OK"<<std::endl<<"Selection des points query appartenant a l'emprise..."<<std::flush;
    kptmp.clear();  kptmp.reserve(kpquery.size());
    for(std::vector<KeyPoint>::const_iterator it=kpquery.begin();it!=kpquery.end();++it){
      if(emprise_data_dans_query.contient((*it).x(),(*it).y())) kptmp.push_back(*it);
    }
    if(kptmp.empty()){if(verbose){StdOut()<<"Pas assez de points query"<<std::endl;} return SaveTieP(ResultMEC<KeyPoint>());}
    kpquery=kptmp;

    if(verbose)StdOut()<<"OK"<<std::endl;
  }else{if(verbose)StdOut()<<"Pas d'emprise..."<<std::endl;}

  //rootsift
  if(rootsift){
    if(verbose){StdOut()<<"Preparation Rootsift."<<std::endl;}
    SIFT2RootSIFT(kpdata);
    SIFT2RootSIFT(kpquery);
  }

  //Multi-scale : quick matchings on the biggest points, to reject early the pairs without enough matches
  if(!mMulScale.empty()){
    const auto aSelectSigma=[](const std::vector<KeyPoint> & aVKp,double aSigmaMin){
      std::vector<KeyPoint> aRes;
      for(const auto & aKp : aVKp){
        if(aKp.sigma()>aSigmaMin){aRes.push_back(aKp);}
      }
      return aRes;
    };
    for(size_t aK=0;aK+1<mMulScale.size();aK+=2){
      const std::vector<KeyPoint> aVData=aSelectSigma(kpdata,mMulScale[aK]);
      const std::vector<KeyPoint> aVQuery=aSelectSigma(kpquery,mMulScale[aK]);
      AppariementDescripteurs appdesc;
      appdesc.verbose()=verbose;
      appdesc.ratiodistances()=filtreratio;
      appdesc.maxPtsAvisiter()=maxPtsAVisiterDansKDTree;
      std::vector<unsigned int> iddata_app, idquery_app;
      appdesc.apparie(aVData,aVQuery,iddata_app,idquery_app);
      if(verbose){StdOut()<<"Sigma>"<<mMulScale[aK]<<" : "<<aVData.size()<<"/"<<aVQuery.size()<<" points, "<<iddata_app.size()<<" matches"<<std::endl;}
      if(static_cast<double>(iddata_app.size())<mMulScale[aK+1]){return SaveTieP(ResultMEC<KeyPoint>());}
    }
    if(mMulScale.size()%2==1){
      kpdata=aSelectSigma(kpdata,mMulScale.back());
      kpquery=aSelectSigma(kpquery,mMulScale.back());
      if(kpdata.empty() || kpquery.empty()){return SaveTieP(ResultMEC<KeyPoint>());}
    }
  }

  ResultMEC<KeyPoint> mec;

  if(tailledalle<1){
    //------------------------------------------------
    //Appariement
    AppariementDescripteurs appdesc;
    appdesc.verbose()=verbose;
    appdesc.ratiodistances()=filtreratio;//ajout 2017
    appdesc.maxPtsAvisiter()=maxPtsAVisiterDansKDTree;//Ajout 2020
    std::vector<unsigned int> iddata_app, idquery_app;
    appdesc.apparie(kpdata,kpquery,iddata_app,idquery_app);
  
    //------------------------------------------------
    //On recupere uniquement les points 2D
    mec.pts1().resize(iddata_app.size());
    mec.pts2().resize(idquery_app.size());
    for(unsigned int n=0;n<mec.size();n++){
      mec.pt1(n)=kpdata[iddata_app[n]].sansdesc();//.xy();
      mec.pt2(n)=kpquery[idquery_app[n]].sansdesc();//.xy();
    }
    if(verbose)StdOut()<<mec.card()<<" points apparies."<<std::endl;
  }else{
    //Il faut commencer par calculer l'emprise des points data...
    double Xmin=kpdata.front().x();
    double Ymin=kpdata.front().y();
    double Xmax=Xmin;
    double Ymax=Ymin;
    for(std::vector<KeyPoint>::const_iterator it=kpdata.begin();it!=kpdata.end();++it){
      if((*it).X()<Xmin){Xmin=(*it).X();}else if((*it).X()>Xmax){Xmax=(*it).X();}
      if((*it).Y()<Ymin){Ymin=(*it).Y();}else if((*it).Y()>Ymax){Ymax=(*it).Y();}
    }
    if(verbose){StdOut()<<"("<<Xmin<<";"<<Ymin<<") -> ("<<Xmax<<";"<<Ymax<<")"<<std::endl;}
    //if(emprise_query_dans_data.contient((*it).x(),(*it).y())) kptmp.push_back(*it);
    double dX=Xmax-Xmin;
    double dY=Ymax-Ymin;
    if(verbose){StdOut()<<dX/tailledalle<<" x "<<dY/tailledalle<<" dalles"<<std::endl;}
    for(double X0=Xmin;X0<=Xmax;X0=X0+tailledalle){
      double X1=X0+tailledalle;
      for(double Y0=Ymin;Y0<=Ymax;Y0=Y0+tailledalle){
	double Y1=Y0+tailledalle;
	if(verbose){StdOut()<<" Dalle : ("<<X0<<";"<<Y0<<") -> ("<<X1<<";"<<Y1<<")"<<std::endl;}
	std::vector<KeyPoint> kpdatatmp;
	for(std::vector<KeyPoint>::const_iterator it=kpdata.begin();it!=kpdata.end();++it){
	  if((*it).X()<X0){continue;}
	  if((*it).X()>=X1){continue;}
	  if((*it).Y()<Y0){continue;}
	  if((*it).Y()>=Y1){continue;}
	  kpdatatmp.push_back((*it));
	}

	if(verbose){StdOut()<<" "<<kpdatatmp.size()<<" points data"<<std::endl;}
	AppariementDescripteurs appdesc;
	appdesc.verbose()=verbose;
	appdesc.ratiodistances()=filtreratio;//ajout 2017
	appdesc.maxPtsAvisiter()=maxPtsAVisiterDansKDTree;//Ajout 2020
	std::vector<unsigned int> iddata_app, idquery_app;
	appdesc.apparie(kpdatatmp,kpquery,iddata_app,idquery_app);
	
	//On recupere uniquement les points 2D
	for(unsigned int n=0;n<idquery_app.size();n++){
	  mec.pts1().push_back(kpdatatmp[iddata_app[n]].sansdesc());//.xy();
	  mec.pts2().push_back(kpquery[idquery_app[n]].sansdesc());//.xy();
	}
	if(verbose)StdOut()<<" "<<idquery_app.size()<<" points apparies."<<std::endl;

      }
    }
    if(verbose)StdOut()<<mec.card()<<" points apparies."<<std::endl;
  }
  

  //------------------------------------------------
  //FiltrageSigne (au cas ou)
  if(usefiltresigne){
    if(verbose)StdOut()<<"Filtre signe :"<<std::endl;
    FiltreSigne filtresigne;
    filtresigne.filtre(mec.pts1(),mec.pts2());
    if(verbose)StdOut()<<mec.card()<<" points apparies."<<std::endl;
  }
  
  //------------------------------------------------
  //FiltrageVoisinage (au cas ou)
  if(usefiltrevoisinage){
    if(verbose)StdOut()<<"Filtre voisinage :"<<std::endl;
    FiltreVoisinage filtrevoisinage;
    filtrevoisinage.filtre(mec.pts1(),mec.pts2(),m_neighiter);
    if(verbose)StdOut()<<mec.card()<<" points apparies."<<std::endl;
  }

  //------------------------------------------------
  //FiltrageAppariementUnique (au cas ou)
  if(usefiltreappariementunique){
    if(verbose)StdOut()<<"Filtre appariement unique :"<<std::endl;
    FiltreAppariementUnique filtreappariementunique(true);
    filtreappariementunique.filtre(mec.pts1(),mec.pts2()); 
    if(verbose)StdOut()<<mec.card()<<" points apparies."<<std::endl;
  }else if(usefiltredoublons){//simple filtrage des doublons dans ce cas...
    FiltreAppariementUnique::FiltrageDoublons(mec.pts1(),mec.pts2());
    if(verbose)StdOut()<<mec.card()<<" points apparies."<<std::endl;
  }

  //------------------------------------------------
  //Sauvegarde du resultat
  return SaveTieP(mec);
}


void cAppli_MatchSIFT::GenerateMultTieP()
{
}


int cAppli_MatchSIFT::Exe()
{
  //  Need to SetMode and Pair mode write at the same place
  //  if(LevelCall()>0){SetReportCmdName(TheSpecMatchSIFTSet.Name());}
   SetReportCmdName(TheSpecMatchSIFTSet.Name());
   SetReportSubDir(mPhProj.DPTieP().DirOut());

   const std::string aIdReport="Match_"+mPhProj.DPTieP().DirOut();
   InitReportCSV(aIdReport,"csv",true,{"Im1","Im2","NbPts","Time"});

   std::vector<KeyPoint> kpdata,  kpquery;
   const double aT0=SecFromT0();
   int aResult =  ExeVectorKP(kpdata,kpquery);

   if(!mIsSet && aResult==EXIT_SUCCESS){
     AddOneReportCSV(aIdReport,{mNameIm1,mNameIm2,ToStr(mNbMatch),ToStr(SecFromT0()-aT0)});
   }

   if (mIsInBenchMode&&(aResult==EXIT_SUCCESS) && (LevelCall()==0) && (mGenTiepMul))
   {
       GenerateMultTieP();
   }
   return aResult;
}

  cAppli_MatchSIFT:: cAppli_MatchSIFT(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli & aSpec,bool aIsSet):
    cMMVII_Appli (aVArgs,aSpec),
    mPhProj(*this),
    mIsSet(aIsSet),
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
    m_octavemax(-2)

{
}

  //====================  Appli MatchSIFT SPEC =======================================================
  
tMMVII_UnikPApli Alloc_MatchSIFT(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli & aSpec)
{
   return tMMVII_UnikPApli(new cAppli_MatchSIFT(aVArgs,aSpec,false));
}

tMMVII_UnikPApli Alloc_MatchSIFTSet(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli & aSpec)
{
   return tMMVII_UnikPApli(new cAppli_MatchSIFT(aVArgs,aSpec,true));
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

cSpecMMVII_Appli  TheSpecMatchSIFTSet
(
     "TieP-SIFTMatch",
     Alloc_MatchSIFTSet,
     "Match SIFT keypoints of a set of pairs of images, in parallel (calls MatchSIFT)",
     {eApF::TieP},
     {eApDT::Image},
     {eApDT::TieP},
      __FILE__
);



};
