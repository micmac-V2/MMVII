#include "MMVII_DeclareCste.h"
#include "MMVII_Image2D.h"

/**
   \file cAppliImageAddLegend.cpp

   \brief Command adding a text legend at the bottom of an image
*/

namespace MMVII
{

namespace  // private
{

constexpr int TheSpace   = 1;   ///< Horizontal space between 2 glyphs

/// The basic font has a limited set of characters, others are replaced by '_'
std::string FontSafeString(const std::string & aStr)
{
    std::string aRes = aStr;
    for (auto & aC : aRes)
    {
        bool isOk = std::isalnum(static_cast<unsigned char>(aC)) && (static_cast<unsigned char>(aC)<128);
        if (!(isOk || (aC==' ') || (aC=='.') || (aC=='_')))
           aC = '_';
    }
    return aRes;
}

/// Command line strings are UTF-8, fonts are Latin-1 : convert, chars out of Latin-1 are replaced by '?'
std::string Utf8ToLatin1(const std::string & aStr)
{
    std::string aRes;
    for (size_t aK=0 ; aK<aStr.size() ; aK++)
    {
        unsigned char aC = aStr[aK];
        if (aC < 0x80)
        {
           aRes += char(aC);
        }
        else
        {
           int aNbCont = ((aC&0xE0)==0xC0) ? 1 : ((aC&0xF0)==0xE0) ? 2 : ((aC&0xF8)==0xF0) ? 3 : 0;
           int aCode = (aNbCont==1) ? (aC&0x1F) : 256;  // only 2-bytes sequences can be in Latin-1
           for (int aI=0 ; (aI<aNbCont) && (aK+1<aStr.size()) && ((aStr[aK+1]&0xC0)==0x80) ; aI++)
           {
               aK++;
               aCode = (aCode<<6) | (static_cast<unsigned char>(aStr[aK])&0x3F);
           }
           aRes += (aCode<256) ? char(aCode) : '?';
        }
    }
    return aRes;
}

/// Cut a string in lines of at most aNbC chars, words are cut only when longer than a line
/// Blanks between words are kept, except the ones at a line break
/// The first line has at most aNbC1 chars (aNbC1<=aNbC), it is left empty if the first word only fits in the next ones
std::vector<std::string> WrapWords(const std::string & aStr,int aNbC1,int aNbC)
{
    std::vector<std::string> aRes;
    std::string aCur;  // current line
    auto aMaxLen = [&]() {return aRes.empty() ? aNbC1 : aNbC;};  // max size of current line

    size_t aPos = 0;
    while (aPos < aStr.size())
    {
        size_t aBegWord = std::min(aStr.find_first_not_of(' ',aPos),aStr.size());
        std::string aSep = aStr.substr(aPos,aBegWord-aPos);
        size_t aEnd = std::min(aStr.find(' ',aBegWord),aStr.size());
        std::string aWord = aStr.substr(aBegWord,aEnd-aBegWord);
        aPos = aEnd;
        if (aWord.empty())  // only trailing blanks
           break;

        // a too long word is cut in pieces, all but the last are full lines
        while (int(aWord.size()) > aNbC)
        {
            if (!aCur.empty())
            {
                aRes.push_back(aCur);
                aCur.clear();
            }
            int aLen = aMaxLen();
            aRes.push_back(aWord.substr(0,aLen));
            aWord = aWord.substr(aLen);
        }

        if (aCur.empty())
        {
           if (int(aWord.size()) > aMaxLen())
              aRes.push_back(aCur);
           aCur = aWord;
        }
        else if (int(aCur.size() + aSep.size() + aWord.size()) <= aMaxLen())
           aCur += aSep + aWord;
        else
        {
           aRes.push_back(aCur);
           aCur = aWord;
        }
    }
    if (!aCur.empty() || aRes.empty())  // an empty string gives an empty line
       aRes.push_back(aCur);

    return aRes;
}

/// Same as WrapWords, but leading blanks of aStr are kept (indentation) on all the lines
std::vector<std::string> WrapString(const std::string & aStr,int aNbC1,int aNbC)
{
    size_t aIndent = std::min(aStr.find_first_not_of(' '),aStr.size());
    aIndent = std::min(aIndent,size_t(aNbC1-1));  // at least one useful char per line

    std::vector<std::string> aRes = WrapWords(aStr.substr(aIndent),aNbC1-int(aIndent),aNbC-int(aIndent));
    for (auto & aLine : aRes)
    {
        if (!aLine.empty())
           aLine = std::string(aIndent,' ') + aLine;
    }
    return aRes;
}

};

/**  Command adding, at the bottom of an image, a legend made of one or several strings */

class cAppli_ImageAddLegend : public cMMVII_Appli
{
     public :
        cAppli_ImageAddLegend(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec);
        int Exe() override;
        cCollecSpecArg2007 & ArgObl(cCollecSpecArg2007 & anArgObl) override ;
        cCollecSpecArg2007 & ArgOpt(cCollecSpecArg2007 & anArgOpt) override ;

     private :
        std::string               mNameIn;    ///< Input image
        std::string               mStr;       ///< Text of the legend
        std::vector<std::string>  mStrAdd;    ///< Additional texts, each one starting a new line
        std::string               mNameOut;   ///< Output image, default "Legend_"+input
        std::string               mNameFont;  ///< Image of font (abcdaire), default basic MMVII font
        int                       mZoom;      ///< Zoom of the font
        int                       mMargin;    ///< Margin around the legend (pixels)
        int                       mLineSpace; ///< Space between 2 lines (pixels)
        tREAL8                    mIndent;    ///< Right shift of 1st line of paragraphs, unit = font width x zoom
        cPt3di                    mColText;   ///< Colour of text
        cPt3di                    mColBack;   ///< Colour of background of the legend
};

cCollecSpecArg2007 & cAppli_ImageAddLegend::ArgObl(cCollecSpecArg2007 & anArgObl)
{
    return anArgObl
              <<  Arg2007(mNameIn,"Name of input image",{eTA2007::FileImage})
              <<  Arg2007(mStr,"Text of the legend")
    ;
}

cCollecSpecArg2007 & cAppli_ImageAddLegend::ArgOpt(cCollecSpecArg2007 & anArgOpt)
{
    return anArgOpt
              << AOpt2007(mNameOut,CurOP_Out,"Name of out file, Def=\"Legend_\"+Input",{})
              << AOpt2007(mStrAdd,"StrAdd","Additional text, on a new line, can be repeated",{eTA2007::CanRepeat})
              << AOpt2007(mNameFont,"Font","Image of font (abcdaire), file or name in MMVII-RessourceDir/Fonts, Def=basic MMVII font",{{eTA2007::AllowedValues,ToS(cRGBImage::ListABCD())}})
              << AOpt2007(mZoom,"Zoom","Zoom of the font",{eTA2007::HDV})
              << AOpt2007(mMargin,"Margin","Margin around the legend, in pixels",{eTA2007::HDV})
              << AOpt2007(mLineSpace,"LineSpace","Space between 2 lines, in pixels",{eTA2007::HDV})
              << AOpt2007(mIndent,"Indent","Right shift of the first line of each paragraph, in number of chars (font width x Zoom)",{eTA2007::HDV})
              << AOpt2007(mColText,"ColText","Colour of text, RGB in [0,255]",{eTA2007::HDV})
              << AOpt2007(mColBack,"ColBack","Colour of legend background, RGB in [0,255]",{eTA2007::HDV})
    ;
}

int cAppli_ImageAddLegend::Exe()
{
    if (!IsInit(&mNameOut))
       mNameOut = "Legend_" + FileOfPath(mNameIn);

    MMVII_INTERNAL_ASSERT_User(mZoom>=1,eTyUEr::eUnClassedError,"Zoom must be >= 1");
    MMVII_INTERNAL_ASSERT_User(mMargin>=0,eTyUEr::eUnClassedError,"Margin must be >= 0");
    MMVII_INTERNAL_ASSERT_User(mLineSpace>=0,eTyUEr::eUnClassedError,"LineSpace must be >= 0");
    MMVII_INTERNAL_ASSERT_User(mIndent>=0,eTyUEr::eUnClassedError,"Indent must be >= 0");

    cRGBImage aImIn = cRGBImage::FromFile(mNameIn);
    cPt2di aSzIn = aImIn.ImR().DIm().Sz();

    // number of chars fitting in the width
    cPt2di aSzChar = cRGBImage::SzCharABCD(mNameFont);
    int aStepX = (aSzChar.x()+TheSpace)*mZoom;
    int aWidth = aSzIn.x() - 2*mMargin + TheSpace*mZoom;
    int aNbC  = aWidth / aStepX;
    int aPixIndent = round_ni(mIndent*aSzChar.x()*mZoom);
    int aNbC1 = (aWidth-aPixIndent) / aStepX;  // first line of a paragraph
    MMVII_INTERNAL_ASSERT_User(aNbC1>=1,eTyUEr::eUnClassedError,"Image too narrow for the legend");

    std::vector<std::string> aVStr {mStr};
    aVStr.insert(aVStr.end(),mStrAdd.begin(),mStrAdd.end());

    std::vector<std::string> aVLines;
    std::vector<int>         aVShift;  // horizontal shift of each line
    for (const auto & aStr : aVStr)
    {
        int aShift = aPixIndent;
        for (const auto & aLine : WrapString(mNameFont.empty() ? FontSafeString(aStr) : Utf8ToLatin1(aStr),aNbC1,aNbC))
        {
            aVLines.push_back(aLine);
            aVShift.push_back(aShift);
            aShift = 0;
        }
    }

    int aStepY = aSzChar.y()*mZoom + mLineSpace;
    int aHAdd  = int(aVLines.size()) * aStepY - mLineSpace + 2*mMargin;

    cRGBImage aImOut(cPt2di(aSzIn.x(),aSzIn.y()+aHAdd),mColBack);
    for (const auto & aPix : aImIn.ImR().DIm())
        aImOut.SetRGBPix(aPix,aImIn.GetRGBPix(aPix));

    for (size_t aK=0 ; aK<aVLines.size() ; aK++)
    {
        aImOut.DrawStringABCD
        (
            mNameFont,aVLines[aK],mColText,
            cPt2dr(mMargin+aVShift[aK],aSzIn.y()+mMargin+aK*aStepY),cPt2dr(0,0),
            mZoom
        );
    }

    aImOut.ToFile(mNameOut);

    return EXIT_SUCCESS;
}

cAppli_ImageAddLegend::cAppli_ImageAddLegend(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec) :
    cMMVII_Appli  (aVArgs,aSpec),
    mZoom         (1),
    mMargin       (20),
    mLineSpace    (4),
    mIndent       (1.0),
    mColText      (0,0,0),
    mColBack      (255,255,255)
{
}

tMMVII_UnikPApli Alloc_ImageAddLegend(const std::vector<std::string> & aVArgs,const cSpecMMVII_Appli & aSpec)
{
   return tMMVII_UnikPApli(new cAppli_ImageAddLegend(aVArgs,aSpec));
}

cSpecMMVII_Appli  TheSpec_ImageAddLegend
(
     "ImageAddLegend",
      Alloc_ImageAddLegend,
      "Add a text legend, with word wrapping, at the bottom of an image",
      {eApF::ImProc},
      {eApDT::Image},
      {eApDT::Image},
      __FILE__
);

}; // MMVII
