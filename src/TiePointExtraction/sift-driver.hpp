#ifndef _SIFTDRIVER_HPP_
#define _SIFTDRIVER_HPP_

#include "sift.hpp"
#include "KeyPoint.h"
#include "AccesImage.hpp"
#include "PreparationImage.hpp"
#include "sift-driver_parametres.hpp"
#include "outilsstring/Stringpp.hpp"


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
}

//=========================================================
//SiftDriver
//Classe de surcouche par rapport aux classes de sift++ (Vedaldi)
// 
// Le parametrage est assure par ParametrageSiftDriver
// Permet d'extaire les points de Lowe d'une image en la dallant
//=========================================================
class SiftDriver{
 protected:
  ParametrageSiftDriver _parametres;

 public:
  //------------------------------
  //Constructeurs - Destructeurs
  SiftDriver(const ParametrageSiftDriver & parametres):_parametres(parametres){}
  SiftDriver(){}
  virtual ~SiftDriver(){}

  //------------------------------
  //Acces aux parametres
  const ParametrageSiftDriver & parametres() const{return _parametres;}
  ParametrageSiftDriver & parametres() {return _parametres;}


  //------------------------------
  //Fonctions de traitement

  //Traitement d'une image complete
  template<class TFluxSortieKeypoint>
    inline const int traiter_image(const std::string & adresseimg,
				   TFluxSortieKeypoint & ffkey);
  
  //Traitement d'une image complete
  template<class TFluxSortieKeypoint>
    inline const int traiter_image(const AccesImage & imgf,
				   TFluxSortieKeypoint & ffkey);
  

  //--------------------------------
  //Operation elementaire :Traitement d'une dalle
  // buffer : image (dans le format de Vedaldi)
  // aBoxIn : box of the tile in the whole image ; aBoxOut : the points it keeps (the aBoxOut are a partition of the image)
  // aNbOct : number of octaves
  // fkey : flux de sortie
  template<class TFluxSortieKeypoint> 
    inline const int traiter_dalle(VL::ImageBuffer & buffer,
			    const MMVII::cBox2di & aBoxIn, const MMVII::cBox2di & aBoxOut,
			    const int aNbOct,
			    TFluxSortieKeypoint & fkey);
  

};



template<class TFluxSortieKeypoint>
inline const int SiftDriver::traiter_image(const std::string & adresseimg,
					   TFluxSortieKeypoint & ffkey){
  return traiter_image(AccesImage(adresseimg),ffkey);
}

template<class TFluxSortieKeypoint>
inline const int SiftDriver::traiter_image(const AccesImage & imgf,
					   TFluxSortieKeypoint & ffkey){
  const MMVII::cBox2di aBoxIm(MMVII::cPt2di(0,0),imgf().Sz());
  const int aTile=parametres().dallage().taille_souhaitee_dalle();
  const int anOverlap=parametres().dallage().overlap();
  const MMVII::cParseBoxInOut<2> aParser=MMVII::cParseBoxInOut<2>::CreateFromSizeCste(aBoxIm,aTile);

  // The radiometric normalization and the number of octaves must be the same for all tiles
  ParametragePretraitement aPretraitement=parametres().pretraitement();
  if(aPretraitement.maxim()<=0){
    aPretraitement.maxim()=PreparationImage().MaxValue(imgf,aPretraitement,aParser);
  }
  int aNbOct=parametres().sift().nboctaves();
  if(aNbOct<1){
    const int aSzRef=std::min(aTile,std::min(aBoxIm.Sz().x(),aBoxIm.Sz().y()));
    aNbOct=std::max(int(std::floor(log2(aSzRef)))-parametres().sift().firstoctave()-4,1);
  }

  for(const auto & anIndex : aParser.BoxIndex()){
    // Octave o keeps one pixel out of 2^o from the corner of the buffer : align this corner on a
    // multiple of 64, so that the same pixels are kept as without tiles
    constexpr int aPyrAlign=64;
    const MMVII::cBox2di aBoxOv=aParser.BoxInput(anIndex,anOverlap);
    const MMVII::cBox2di aBoxIn((aBoxOv.P0()/aPyrAlign)*aPyrAlign,aBoxOv.P1());
    const MMVII::cBox2di aBoxOut=aParser.BoxOutput(anIndex);
    if(std::min(aBoxIn.Sz().x(),aBoxIn.Sz().y())<2){continue;}
    if(parametres().verbose()) MMVII::StdOut()<<"Tile "<<aBoxOut.P0()<<" "<<aBoxOut.P1()<<std::endl;
    VL::ImageBuffer buffer;
    PreparationImage().GetDalle(imgf,aPretraitement,aBoxIn,buffer);
    traiter_dalle(buffer,aBoxIn,aBoxOut,aNbOct,ffkey);
  }
  return 0;
}


template<class TFluxSortieKeypoint> 
inline const int SiftDriver::traiter_dalle(VL::ImageBuffer & buffer,
					   const MMVII::cBox2di & aBoxIn, const MMVII::cBox2di & aBoxOut,
					   const int aNbOct,
					   TFluxSortieKeypoint & fkey){
  
  // Is the point, in tile coordinates, owned by this tile ? (half open box, in image coordinates)
  const double X0=aBoxIn.P0().x();
  const double Y0=aBoxIn.P0().y();
  auto isOwned=[&](double aX,double aY){
    return (aX+X0>=aBoxOut.P0().x()) && (aX+X0<aBoxOut.P1().x())
        && (aY+Y0>=aBoxOut.P0().y()) && (aY+Y0<aBoxOut.P1().y());
  };
  
  int omin=parametres().sift().firstoctave();
  int O=aNbOct;
  int S=parametres().sift().nblevels();
  
  // ---------------------------------------------------------------
  //                                            Gaussian scale space
  // ---------------------------------------------------------------    
  if(parametres().verbose())MMVII::StdOut() << "Calcul Gaussian scale space ... " <<std::flush ;
  
  // initialize scalespace
  VL::Sift sift(buffer.data, buffer.width, buffer.height, 
		parametres().sift().sigman(), parametres().sift().sigma0(),
		O, S,
		omin, -1, S+1) ;
  
  if(parametres().verbose()) MMVII::StdOut() << "("<<O<<" octaves a partir de "<<omin<<", "<<S<< " niveaux par octave) OK."<<std::endl ;
  
  delete [] buffer.data;
  
  /*
  // ---------------------------------------------------------------
  //                                       Save Gaussian scale space
  // ---------------------------------------------------------------    
  
  if(savegss) {
  verbose &&std:: cout<<"Saving Gaussian scale space."<<std::endl ;
    stringpp imageBasename(outputFilename.newSupprExtension());
    for(int o = omin ; o < omin + O ; ++o) {
      for(int s = 0 ; s < S ; ++s) {
        std::ostringstream suffix ;
        suffix<<'.'<<o<<'.'<<s<<".pgm" ;
        std::string imageFilename = imageBasename + suffix.str() ;
        verbose && std::cout << "Saving octave " <<o
                             << " level "<<s
	       		     << " to '"<<imageFilename<<"' ..."<<std::flush ;
        std::ofstream fout(imageFilename.c_str()) ;
        if(!fout.good()) 
	      VL_THROW("Could not open '"<<imageFilename<<'\'') ;
	      
        VL::insertPgm(fout,sift.getLevel(o,s),sift.getOctaveWidth(o),sift.getOctaveHeight(o));
        fout.close();
        verbose && std::cout<<" done."<<std::endl ;
      }
    }
  }
  */
      
  // ---------------------------------------------------------------
  //                                                   SIFT detector
  // ---------------------------------------------------------------    
  
  if(!parametres().sift().haveKeypoints() && parametres().sift().siftdense()==0) {
    if(parametres().verbose()) MMVII::StdOut() << "Detecteur SIFT (threshold:"<<parametres().sift().threshold()
					<< ", edge-threshold: "<<parametres().sift().edgeThreshold()
					<< ") ..."<<std::flush ;
    
    sift.detectKeypoints(parametres().sift().threshold(), parametres().sift().edgeThreshold(), parametres().sift().signe());

    if(parametres().verbose()) MMVII::StdOut() <<"OK "<<std::endl;
  }else if(parametres().sift().haveKeypoints()){
    //Reads keypoint from file, compute descriptors
    //A REACTIVER UN JOUR, mais plutot plus haut (cf lecture et decoupage en dalle)
    for(std::vector<T3D<float> >::const_iterator ipadecrire=_parametres.sift().KeyPointsADecrire().begin();ipadecrire!=_parametres.sift().KeyPointsADecrire().end();++ipadecrire){
      T3D<float> kptmp((*ipadecrire).X(),(*ipadecrire).Y(),(*ipadecrire).Z());
      kptmp.x()=kptmp.X()-X0;
      kptmp.y()=kptmp.Y()-Y0;
      if(!isOwned(kptmp.X(),kptmp.Y())){continue;}
      sift.setKeypoints(sift.getKeypoint(kptmp.X(),kptmp.Y(),kptmp.Z()));
    }
  }else if(parametres().sift().issiftdense()){//if(parametres().sift().siftdense()!=0){
    double iz;
    if(parametres().sift().issiftdensescalefixe()){
      iz=parametres().sift().siftdensescalefixe(); 
    }else{
      iz=sift.getScaleFromIndex(parametres().sift().firstoctave(),0);
    }
    //std::cout<<iz<<std::endl;
    //if(verbose){std::cout<<iz<<std::endl;}
    //double iz=1.0;//ca marche pour les vignes...
    // the grid is defined in image coordinates, it does not depend on the tiles
    const double aStep=parametres().sift().siftdense();
    for(int kx=int(std::ceil(aBoxOut.P0().x()/aStep)); kx*aStep<aBoxOut.P1().x(); kx++){
      for(int ky=int(std::ceil(aBoxOut.P0().y()/aStep)); ky*aStep<aBoxOut.P1().y(); ky++){
	sift.setKeypoints(sift.getKeypoint(kx*aStep-X0,ky*aStep-Y0,iz));
      } 
    }
  }
  
  // ---------------------------------------------------------------
  //                               SIFT orientations and descriptors
  // ---------------------------------------------------------------    
  
  if( parametres().verbose() ) {
    if( !parametres().sift().noorient() &&  parametres().sift().nodescr()) MMVII::StdOut()<<"Calcul orientations...";
    if(  parametres().sift().noorient() && !parametres().sift().nodescr()) MMVII::StdOut()<<"Calcul descripteurs...";
    if( !parametres().sift().noorient() && !parametres().sift().nodescr()) MMVII::StdOut()<<"Calcul orientations and descripteurs...";
    if(  parametres().sift().noorient() &&  parametres().sift().nodescr()) MMVII::StdOut()<<"Fin..."; 
    MMVII::StdOut()<<std::flush ;
  }
  
  {     
    int taille_descr=128;
    if(parametres().sift().nodescr()){taille_descr=0;}
    KeyPoint kp(taille_descr);
    VL::float_t descr[128];
    {
      // -------------------------------------------------------------
      // Compute orientations and descriptors
      // -------------------------------------------------------------
      VL::float_t angles[4] ;
      for(VL::Sift::KeypointsConstIter iter=sift.keypointsBegin();iter!=sift.keypointsEnd();++iter){
	//std::cout<<iter->o<<" "<<iter->x<<" "<<iter->y<<" "<<iter->s<<" "<<iter->ix<<" "<<iter->iy<<" "<<iter->is<<" "<<iter->sigma<<std::endl;//affichage test 29/06/2011

	//Prise en compte des marges (et a garder dans le cas general)
	if(!isOwned(iter->x,iter->y)){
	  //std::cout<<"HZ : "<<iter->x<<" "<<iter->y<<std::endl;
	   continue;
	}
	
	// detect orientations
	int nangles ;
	if( ! parametres().sift().noorient() ) {
	  nangles = sift.computeKeypointOrientations(angles, *iter) ;
	}else{
	  nangles = 1;
	  angles[0] = VL::float_t(0) ;
	}
	
	// compute descriptors
	for(int a = 0 ; a < nangles ; ++a) {
	  kp.x()=iter->x+X0;
	  kp.y()=iter->y+Y0;
	  kp.sigma()=iter->sigma;
	  kp.angle()=angles[a];
	  kp.signe()=iter->signe;//Ajout du "signe" du point (< ou >)
	  
	  if(!parametres().sift().nodescr()) {
	    sift.computeKeypointDescriptor(descr, *iter, angles[a]);
	    KeyPoint::iterator idesc=kp.begin();
	    for(int i=0;i<128;++i,++idesc){(*idesc)=VL::uint8_t(std::min(VL::float_t(255),VL::float_t(512)*descr[i]));}
	    if(parametres().sift().demidescripteur()){kp.DemiDescripteur(8,true);}
	  }
	  fkey<<kp;
	  if(parametres().sift().demidescripteur()){kp.desc().resize(128);}//sinon pb pour le point suivant...
	  
	} // next angle
      } // next keypoint
    }
    //continue;//modif test memoire
    
    if(parametres().verbose()) MMVII::StdOut() << " OK."<<std::endl ;
  }
 
  return 0 ;
}


#endif
