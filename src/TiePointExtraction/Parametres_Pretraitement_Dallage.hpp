#ifndef _PARAMETRES_PRETRAITEMENT_DALLAGE_HPP_
#define _PARAMETRES_PRETRAITEMENT_DALLAGE_HPP_

#include "cMMVII_Appli.h"



//=========================================================
//ParametragePretraitement
//
//Classe de gestion des differents parametres lies a divers pretraitements de l'image : 
// - choix du canal ou de l'intensite
// - utilisation du gradient ? 
// - reetalement
//---------------------------------------------------------
class ParametragePretraitement{
protected :
  int    _canal;//si canal<0, intensite
  bool   _usegradient;//utilisation du gradient
  /*float*/ double  _maxim;
  /*float*/ double  _minim;//pas utilise pour le moment

public:
  ParametragePretraitement(){defaut();}
  virtual ~ParametragePretraitement(){};

  void defaut(){
    _canal          = 0 ;
    _usegradient    = false;
    _maxim          = -1;
    _minim          = 0;
  }

  //Parametres "radiometrie"
  const int canal() const{return _canal;}
  const bool usegradient() const{return _usegradient;}
  const /*float*/ double maxim() const{return _maxim;}
  const /*float*/ double minim() const{return _minim;}

  int & canal() {return _canal;}
  bool & usegradient() {return _usegradient;}
  /*float*/ double & maxim() {return _maxim;}
  /*float*/ double & minim() {return _minim;}

  
};


//=========================================================
//ParametrageDallage
//
//Classe de gestion des parametres parametres lies au decoupage en dalle de l'image a traiter
// - taille souhaitee (maximale) pour une dalle
// - recouvrement optionnel
//---------------------------------------------------------
class ParametrageDallage{
protected:
  //Parametrage du decoupage en dalles
  int _taille_souhaitee_dalle;//taille souhaitee (maximale) de la dalle
  int _overlap; ///< pixels added on each side of a tile when reading it

public:
  ParametrageDallage(){defaut();}
  virtual ~ParametrageDallage(){};

  void defaut(){
    //Parametres decoupage en dalles
    _taille_souhaitee_dalle = 1024;
    _overlap = 64;
  }

  //Parametres "decoupage"
  const int taille_souhaitee_dalle() const{return _taille_souhaitee_dalle;}
  const int overlap() const{return _overlap;}

  int & taille_souhaitee_dalle(){return _taille_souhaitee_dalle;}
  int & overlap() {return _overlap;}
  
};


#endif
