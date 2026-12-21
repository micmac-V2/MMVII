#include "PreparationImage.hpp"


//=================================================
//classe PreparationImage 
// Quelques fonctions de traitement afin de preparer les images :
// - crop de la dalle
// - pretraitements (choix du canal, calcul du gradient, reetalement...) parametres par la classe ParametragePretraitement
// - conversion du format externe (classe ImageMemoire) vers le format interne (VLImageBuffer)
//-------------------------------------------------


//==============================================
// Conversion image format interne / format rxterne 
// i.e. vers VL::PgmBuffer, et inversement
//----------------------------------------------

void ConversionVLBufferVersImage(ImageMemoire & ima, VL::pixel_t const* im, const int width, const int height){
  ima=ImageMemoire(MMVII::cPt2di(width,height));
  MMVII::tREAL4** ptima=ima.DIm().ExtractRawData2D();
  for(int y=0;y<height;++y){
    for(int x=0;x<width;++x){
      ptima[y][x]=(float)(*im++);
    }
  }
  
}

void ConversionImageVersVLBuffer(/*const*/ ImageMemoire & ima, VL::pixel_t * im, const int width, const int height){
  MMVII::tREAL4** ptima=ima.DIm().ExtractRawData2D();
  for(int y=0;y<height;++y){
    for(int x=0;x<width;++x){
      (*im++)=ptima[y][x];//ima(x,y);
    }
  }
}


const float gradient(MMVII::tREAL4** pt, const int i, const int j, const int NbColonnes, const int NbLignes){
  if(i<=0 || j<=0 || i>=(int)NbColonnes-1 || j>=(int)NbLignes-1){return 0;}//bord a 0
  double val=pow((double)pt[j][i+1]-(double)pt[j][i-1],2.0)+pow((double)pt[j+1][i]-(double)pt[j-1][i],2.0);
  return val=sqrt(val)/2.0;
}



void PreparationImage::ChangementFormatExterneVersInterne(/*const*/ ImageMemoire & im,
							  VL::ImageBuffer & buffer, 
							  const int canal,//=0
							  const bool usegradient,//=false
							  const float maxim,//=-1
							  const float minim//=0
							  ) const{
  buffer.width=im.DIm().Sz().x();//im.GetNbColonnes();
  buffer.height=im.DIm().Sz().y();//GetNbLignes();
  buffer.data=new VL::pixel_t [ buffer.width*buffer.height ];
  VL::pixel_t * pt; 
  pt=buffer.data;//n=j*nbcolonnes+i
  float valmax=0;
  double coefreetal;
  float val;
  MMVII::tREAL4** ptima=im.DIm().ExtractRawData2D();
  for(int j=0;j<(int)buffer.height;j++){
    for(int i=0;i<(int)buffer.width;i++){
      if(!usegradient){
	val=ptima[j][i];//im.valeur(i,j,canal);//(float)ValeurPixel(im,i,j,canal);
      }else{
	//TODO
	val=gradient(ptima,i,j,buffer.width,buffer.height);//im.gradient(i,j,canal);//(float)Gradient(im,i,j,canal);
      }
      (*pt)=val;
      if(maxim<=0){
	if(val>valmax){valmax=val;}
      }
      pt++;
    }
  }
  //  std::cout<<"valeur maximale : "<<valmax<<std::endl;
  if(maxim<=0){
    coefreetal=(valmax>minim)?1.0/(valmax-minim):0.0;
  }else{
    coefreetal=(maxim>minim)?1.0/(maxim-minim):0.0;
  }
  pt=buffer.data;
  for(int n=0;n<buffer.width*buffer.height;n++,pt++){
    if(minim!=0){(*pt)=((*pt)-minim)*coefreetal;}else{(*pt)=(*pt)*coefreetal;}
  }
    
  //  ImageMemoire I; ConversionVLBufferVersImage(I,buffer.data,buffer.width,buffer.height); I.get().Sauver("tmp_new.tif");//test 
  //SauverImage(std::string("imtest.tif"),buffer.data,buffer.width,buffer.height);
}

void PreparationImage::ChangementFormatExterneVersInterne(/*const*/ ImageMemoire & im, VL::ImageBuffer & buffer, const ParametragePretraitement & parametrage) const{
  ChangementFormatExterneVersInterne(im,buffer,parametrage.canal(),parametrage.usegradient(),parametrage.maxim(),parametrage.minim());
}





  


void PreparationImage::GetDalle(const AccesImage & imgf,
				const ParametragePretraitement & parametrage,
				const MMVII::cBox2di & aBox,
				VL::ImageBuffer & buffer) const{
  ImageMemoire Imagette(aBox.Sz());
  Imagette.Read(imgf(),aBox.P0());
  ChangementFormatExterneVersInterne(Imagette,buffer,parametrage);
}


double PreparationImage::MaxValue(const AccesImage & imgf,
				  const ParametragePretraitement & parametrage,
				  const MMVII::cParseBoxInOut<2> & aParser) const{
  ParametragePretraitement aRaw = parametrage;  // maxim=1 and minim=0 : values are not rescaled
  aRaw.maxim()=1;
  aRaw.minim()=0;

  double aMax=0;
  for(const auto & anIndex : aParser.BoxIndex()){
    // overlap of 1 pixel : the gradient is not computed on the border of the buffer
    VL::ImageBuffer buffer;
    GetDalle(imgf,aRaw,aParser.BoxInput(anIndex,1),buffer);
    for(const auto & aPix : aParser.BoxOutputLoc(anIndex,MMVII::cPt2di(1,1))){
      aMax=std::max(aMax,double(buffer.data[size_t(aPix.y())*buffer.width+aPix.x()]));
    }
    delete [] buffer.data;
  }
  return aMax;
}
