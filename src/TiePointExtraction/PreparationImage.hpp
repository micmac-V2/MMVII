#ifndef _PREPARATIONIMAGE_HPP_
#define _PREPARATIONIMAGE_HPP_
#include "AccesImage.hpp"
#include "sift.hpp"
#include "Parametres_Pretraitement_Dallage.hpp"


//=================================================
//classe PreparationImage 
// Quelques fonctions de traitement afin de preparer les images :
// - crop de la dalle
// - pretraitements (choix du canal, calcul du gradient, reetalement...) parametres par la classe ParametragePretraitement
// - conversion du format externe (classe ImageMemoire) vers le format interne (VLImageBuffer)
//-------------------------------------------------


class PreparationImage{
 protected:
  ParametragePretraitement _parametres;
 public:
  PreparationImage(){}
  PreparationImage(ParametragePretraitement & parametres):_parametres(parametres){}
  virtual ~PreparationImage(){}

  const ParametragePretraitement & parametres() const {return _parametres;}
  ParametragePretraitement & parametres() {return _parametres;}

  /// Read the box aBox (inside the image) and convert it to the SIFT++ format
  void GetDalle(const AccesImage & imgf,
		const ParametragePretraitement & parametrage,
		const MMVII::cBox2di & aBox,
		VL::ImageBuffer & buffer) const;

  /// Max radiometry of the whole image (of its gradient if required), read tile by tile
  double MaxValue(const AccesImage & imgf,
		  const ParametragePretraitement & parametrage,
		  const MMVII::cParseBoxInOut<2> & aParser) const;
  
  /*
  void ChangementFormatExterneVersInterne(const ImageMemoire & im, VL::ImageBuffer & buffer, const int canal=0, const bool usegradient=false, const float maxim=-1, const float minim=0) const;
  void ChangementFormatExterneVersInterne(const ImageMemoire & im, VL::ImageBuffer & buffer, const ParametragePretraitement & parametrage) const;
  void ChangementFormatExterneVersInterne(const ImageMemoire & im, VL::ImageBuffer & buffer) const{
    ChangementFormatExterneVersInterne(im,buffer,_parametres);
  }
  */

  /*
    cIm2D<tREAL4> 
   */

  void ChangementFormatExterneVersInterne(ImageMemoire & im, VL::ImageBuffer & buffer, const int canal=0, const bool usegradient=false, const float maxim=-1, const float minim=0) const;
  void ChangementFormatExterneVersInterne(ImageMemoire & im, VL::ImageBuffer & buffer, const ParametragePretraitement & parametrage) const;
  void ChangementFormatExterneVersInterne(ImageMemoire & im, VL::ImageBuffer & buffer) const{
    ChangementFormatExterneVersInterne(im,buffer,_parametres);
  }

};


#endif
