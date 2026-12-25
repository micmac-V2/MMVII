#include "MMVII_DeclareCste.h"
#include "MMVII_Tpl_Images.h"
#include "MMVII_Sensor.h"
#include "MMVII_2Include_Serial_Tpl.h"

#include<string>
#include<iostream>
#include<iomanip>
#include<fstream>
#include<sstream>
#include<algorithm>

#include "sift-driver.hpp"

namespace MMVII
{

/// Trace of the computation of the SIFT points of one image
struct cSiftCmdInfo
{
    void AddData(const cAuxAr2007 & anAux);

    std::string mCommand;   ///< command line used for this image
    double      mTime = 0;  ///< computation time, in seconds
    int         mNbPts = 0; ///< number of points in the SIFT file
};

void cSiftCmdInfo::AddData(const cAuxAr2007 & anAux)
{
    MMVII::AddData(cAuxAr2007("Command",anAux),mCommand);
    MMVII::AddData(cAuxAr2007("Time",anAux),mTime);
    MMVII::AddData(cAuxAr2007("NbPts",anAux),mNbPts);
}

void AddData(const cAuxAr2007 & anAux,cSiftCmdInfo & anInfo)
{
    anInfo.AddData(anAux);
}

class cAppli_SIFT : public cMMVII_Appli
{
     public :
        cAppli_SIFT(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec,bool isBasic);
        int Exe() override;
        cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override ;
        cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override ;
     private :
        std::string NameCmdFile(const std::string & aNameIm) const; ///< File memorizing the command used for an image
        std::string RemoveInternalArgs(const std::string & aCommand) const; ///< Command without the args added by the master process

        cPhotogrammetricProject mPhProj;
        ParametrageSiftDriver mParametres;
        std::string mNameIn;  ///< Input image name or pattern
        std::string mInputKeyPointsToBeDescribed;

};

std::string cAppli_SIFT::NameCmdFile(const std::string & aNameIm) const
{
   return mPhProj.DPSiftKey().FullDirOut() + "Cmd-" + aNameIm + "." + TaggedNameDefSerial();
}

std::string cAppli_SIFT::RemoveInternalArgs(const std::string & aCommand) const
{
   // They are added after those of the user, the first one being LevCall (see StrCallMMVII)
   return aCommand.substr(0,aCommand.find(" " + GIP_LevCall + "="));
}

cCollecSpecArg2007 & cAppli_SIFT::ArgObl(cCollecSpecArg2007 & anArgObl)
{
   anArgObl
     <<   Arg2007(mNameIn,"Name of input image or pattern",{eTA2007::FileDirProj,{eTA2007::MPatFile,"0"}})
     <<   mPhProj.DPSiftKey().ArgDirOutMand()
     //<<   Arg2007(mNameIn,"Name of input file",{{eTA2007::MPatFile,"0"},eTA2007::FileImage})
   //          <<   Arg2007(mScale,"Scaling factor",{})
   ;
  return anArgObl;
}

cCollecSpecArg2007 & cAppli_SIFT::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
  anArgOpt
    << AOpt2007(mParametres.verbose(),"Verbose","Verbosity",{eTA2007::HDV})
    << AOpt2007(mParametres.sift().firstoctave(),"FirstOctave","First octave (>= -2), -1 : image enlarged by 2",{eTA2007::HDV})
    << AOpt2007(mParametres.sift().nboctaves(),"Octaves","Nb octaves",{eTA2007::HDV})
    << AOpt2007(mParametres.sift().nblevels(),"Levels","Scale levels per octave (Threshold is not adapted)",{eTA2007::HDV})
    << AOpt2007(mParametres.sift().threshold(),"Threshold","Threshold",{eTA2007::HDV})
    << AOpt2007(mParametres.sift().edgeThreshold(),"EdgeThreshold","Edge-threshold",{eTA2007::HDV})
    //    << AOpt2007(mParametres.pretraitement().canal(),"Channel","Channel",{})
    << AOpt2007(mParametres.pretraitement().maxim(),"Max","Gray value mapped to 1, <=0 : maximal value of the image",{eTA2007::HDV})
    << AOpt2007(mParametres.pretraitement().minim(),"Min","Gray value mapped to 0",{eTA2007::HDV})
    << AOpt2007(mParametres.sift().signe(),"Sign","DoG extrema : 0 all, 1 maxima only, -1 minima only",{eTA2007::HDV})

    << AOpt2007(mParametres.pretraitement().usegradient(),"UseGradient","Use gradient image",{eTA2007::HDV})
    << AOpt2007(mParametres.sift().demidescripteur(),"HalfDesc","64-value descriptor, ignoring the sign of the gradient",{eTA2007::HDV})
    << AOpt2007(mParametres.dallage().taille_souhaitee_dalle(),"Tile","Tile size",{eTA2007::HDV})
    << AOpt2007(mParametres.dallage().overlap(),"Overlap","Pixels added on each side of a tile",{eTA2007::HDV})
    << AOpt2007(mParametres.sift().noorient(),"NoOrient","No orientation",{eTA2007::HDV})

    << AOpt2007(mInputKeyPointsToBeDescribed,"InPts","Input keypoints to be described",{eTA2007::HDV,eTA2007::Tuning})
    << AOpt2007(mParametres.sift().siftdense(),"DenseStep","Dense SIFT spatial step",{eTA2007::HDV,eTA2007::Tuning})
    << AOpt2007(mParametres.sift().siftdensescalefixe(),"DenseScale","Dense SIFT fixed scale",{eTA2007::HDV,eTA2007::Tuning})
    << AOpt2007(mParametres.sift().nodescr(),"NoDescr","No descriptor",{eTA2007::HDV,eTA2007::Tuning})
  ;

    /*     anArgOpt
             << AOpt2007(mDilate,"Dilate","Dilatation od gaussian",{eTA2007::HDV})
             << AOpt2007(mForceGray,"FG","Force gray image",{eTA2007::HDV})
             << AOpt2007(mPrefOut,"PrefOut","Prefix for output image",{eTA2007::HDV})
             << AOpt2007(mNameOut,CurOP_Out,"Name of out file, Def=\"$PrefOut\"+Input",{})
   ;
  */
  

   return anArgOpt;
}


  void DecouverteMMVII(const std::string NameIm){
      cDataFileIm2D aFileIn= cDataFileIm2D::Create(NameIm,eForceGray::No);
  MMVII::StdOut()<<aFileIn.Sz()<<std::endl;
  MMVII::StdOut()<<aFileIn.Sz().x()<<std::endl;
  MMVII::StdOut()<<aFileIn.Sz().y()<<std::endl;

  //Apparemment il faut definir la taille de l'image puis decider a partir d'ou on lit...
  cIm2D<tREAL4> aImIn(aFileIn.Sz());
  aImIn.Read(aFileIn,cPt2di(0,0));
  //  aImIn.Read(aFileIn,cBox2di(cPt2di(0,0),cPt2di(10,5)));

  // aImIn.DIm().ExtractRawData2D();
  //(y*longueurligne+x)*taillemem

  /*
  
   for(int i=0;i<aImIn.DIm().Sz().x();i++){
     for(int j=0;j<aImIn.DIm().Sz().y();j++){
       std::cout<<aImIn.DIm().GetV(cPt2di(i,j))<<" ";
     }
     std::cout<<std::endl;
   }
   std::cout<<"AAA"<<std::endl;
   tREAL4** pt=aImIn.DIm().ExtractRawData2D();
   for(int i=0;i<aImIn.DIm().Sz().x();i++){
     for(int j=0;j<aImIn.DIm().Sz().y();j++){
       std::cout<<pt[j][i]<<" ";
     }
     std::cout<<std::endl;
   }


   aImIn.DIm().ToFile("aaaa.tif");
   cIm2D<tREAL4> aImIn1(cPt2di(100,100));
   aImIn1.Read(aFileIn,cPt2di(10,10));
   aImIn1.DIm().ToFile("aaaa.tif");
   pt=aImIn1.DIm().ExtractRawData2D();
   for(int c=0;c<aImIn1.DIm().Sz().x();c++){
     for(int l=0;l<aImIn.DIm().Sz().y();l++){
       std::cout<<pt[l][c]<<" ";
       }
     std::cout<<std::endl;
   }
   

   for(int c=0;c<aImIn1.DIm().Sz().x();c++){
     for(int l=0;l<aImIn1.DIm().Sz().y();l++){
       std::cout<<aImIn1.DIm().GetV(cPt2di(c,l))<<"="<<pt[l][c]<<" ";
     }
     std::cout<<std::endl;
   }
*/

  }

  
int cAppli_SIFT::Exe()
{
  //  std::cout<<"ici0 "<<mNameIn<<std::endl;
  /*
  if (RunMultiSet(0,0))
   {
       return ResultMultiSet();
   }
  */
  //  std::cout<<"ici1 "<<mNameIn<<std::endl;
  //  std::cout<<"ici1 "<<mNameOut<<std::endl;
  


  mPhProj.FinishInit();

  if (RunMultiSet(0,0))  // If a pattern was used, run in // by a recall to itself
     return ResultMultiSet();

  const std::string aNameIm = UniqueStr(0);

  //Gestion des options / arguments : verifications que 
  if(mParametres.sift().nboctaves()<1 && mParametres.sift().nboctaves()!=-1)
     MMVII_UserError(eTyUEr::eBadOptParam,"Number of octaves cannot be smaller than one.");
  if(mParametres.sift().nblevels()< 1)
     MMVII_UserError(eTyUEr::eBadOptParam,"Number of levels cannot be smaller than one.");
  if(mParametres.sift().firstoctave()< -2)
     MMVII_UserError(eTyUEr::eBadOptParam,"First octave cannot be smaller than -2.");
  if(mParametres.dallage().taille_souhaitee_dalle()<64)
     MMVII_UserError(eTyUEr::eBadOptParam,"Tile size cannot be smaller than 64.");
  if(mParametres.dallage().overlap()<0)
     MMVII_UserError(eTyUEr::eBadOptParam,"Overlap cannot be negative.");
  //  if(abs(mParametres.sift().signe())>2){mParametres.sift().signe()=0;}
  if(!mInputKeyPointsToBeDescribed.empty()){mParametres.sift().lireKeyPointsADecrire(mInputKeyPointsToBeDescribed);}

  //Au cas ou l'on souhaite faire du sift dense, on peut revenir sur certains parametres...
  if(mParametres.sift().issiftdense()){
    mParametres.sift().update_cas_siftdense();
    if(mParametres.verbose()){StdOut()<<"siftdense pour un pas de "<<mParametres.sift().siftdense()<<std::endl;}
    if(mParametres.verbose()){StdOut()<<"calcul ne concernant que l'octave "<<mParametres.sift().firstoctave()<<std::endl;}
  }

  stringpp adresse_image(DirProject()+aNameIm);
  const std::string aNameOut = mPhProj.NameSiftKeyOut(aNameIm);
  
  //------------Debut du traitement d'une image----------------
  //Creation du flux de sortie
  const double aT0 = SecFromT0();
  const std::string aNameCmd = NameCmdFile(aNameIm);
  if(ExistFile(aNameCmd)){RemoveFile(aNameCmd,false);}  // no obsolete trace if the computation fails
  std::ofstream fkey(aNameOut.c_str(),std::ios::out | std::ios::binary);
  if(!fkey.good()){MMVII_UserError(eTyUEr::eOpenFile,"Cannot write file "+aNameOut);}
  OutilsIOKeyPoint::FluxSortieKeypoint_fichierbinaire ffkey(fkey);

   
  //Traitement sift de l'image
  SiftDriver siftdriver(mParametres);
  siftdriver.traiter_image(adresse_image,ffkey);
  
  //On peut maintenant ecrire le nombre de points dans le fichier
  if(fkey.fail()){MMVII_UserError(eTyUEr::eOpenFile,"Error while writing file "+aNameOut);}
  ffkey.finir();
  StdOut()<<aNameIm<<" : "<<ffkey.size()<<" points"<<std::endl;
  fkey.close();

  cSiftCmdInfo aCmdInfo;
  aCmdInfo.mCommand = RemoveInternalArgs(CommandOfMain().Com());
  // The serialization does not escape '"' in strings, the file could not be read back
  std::replace(aCmdInfo.mCommand.begin(),aCmdInfo.mCommand.end(),'"','\'');
  aCmdInfo.mTime = SecFromT0() - aT0;
  aCmdInfo.mNbPts = ffkey.size();
  SaveInFile(aCmdInfo,aNameCmd);
  //------------Fin du traitement d'une image------------------

    /*
    { "verbose",            no_argument,            NULL,              'v' },
    { "help",               no_argument,            NULL,              'h' },
    { "output",             required_argument,      NULL,              'o' },
    { "prefix",             required_argument,      NULL,              'p' },
    { "first-octave",       required_argument,      NULL,              'f' },
    { "keypointsadecrire",  required_argument,      NULL,              'k' },
    { "siftdense",          required_argument,      NULL,              'D' },
    { "siftdensescalefixe", required_argument,      NULL,              'd' },
    { "octaves",            required_argument,      NULL,              'O' },
    { "levels",             required_argument,      NULL,              'S' },
    { "threshold",          required_argument,      NULL,              't' },
    { "edge-threshold",     required_argument,      NULL,              'e' },
    { "signe",              required_argument,      NULL,              's' },//Ajout signe < >
    { "canal",              required_argument,      NULL,              'c' },//Ajout canal
    { "gradient",           no_argument,            NULL,              'g' },//utilisation du gradient
    { "demidescripteur",    no_argument,            NULL,              'r' },//demi-descripteur
    { "maxim",              required_argument,      NULL,              'M' },//Valeur maximale 255 ou autre (par defaut -1 = vraie valeur maximale) ?
    { "minim",              required_argument,      NULL,              'm' },//Valeur maximale 255 ou autre (par defaut -1 = vraie valeur maximale) ?
    { "dallage",            required_argument,      NULL,              'T' },
    //    { "binary",          no_argument,            NULL,              'b' }, 
    { "no-descriptors",     no_argument,            &(parametres.sift().nodescr()),          1   },
    { "no-orientations",    no_argument,            &(parametres.sift().noorient()),         1   },
    //    { "save-gss",        no_argument,            &parametres.savegss(),          1   },
    { NULL,              0,                      NULL,              0   }
    */
  
   return EXIT_SUCCESS;
}

  
  cAppli_SIFT:: cAppli_SIFT(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli & aSpec,bool isBasic):
    cMMVII_Appli (aVArgs,aSpec),mPhProj(*this),mParametres(),mInputKeyPointsToBeDescribed("")
{
}

  //====================  Appli SIFT SPEC =======================================================
  
tMMVII_UnikPApli Alloc_SIFT(const std::vector<std::string> &  aVArgs,const cSpecMMVII_Appli & aSpec)
{
   return tMMVII_UnikPApli(new cAppli_SIFT(aVArgs,aSpec,true));
}

  //Descripteur pour faire connaitre la classe au reste de 2007
cSpecMMVII_Appli  TheSpecSIFT
(
     "TieP-SIFTPCar",
     Alloc_SIFT,
     "Detect SIFT keypoints",
     {eApF::TieP},
     {eApDT::Image},
     {eApDT::TieP},
      __FILE__
);



};
