#include "MMVII_PCSens.h"

/**
   \file cAppliTiePAPrioriAnalysis.cpp

   \brief command "TieP-APrioriAnalysis" : analysis of tie points by pairs of images
*/

namespace MMVII
{

/// Analysis of a folder of tie points (does nothing yet)
class cAppli_TiePAPrioriAnalysis : public cMMVII_Appli
{
     public :
        cAppli_TiePAPrioriAnalysis(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec);
        int Exe() override;
        cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override ;
        cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override ;

     private :
        cPhotogrammetricProject  mPhProj;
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

   return EXIT_SUCCESS;
}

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
      {eApDT::Console},
      __FILE__
);


}; // MMVII
