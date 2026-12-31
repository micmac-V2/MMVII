#ifndef _FILTRAGEAPPARIEMENTUNIQUE_HPP_
#define _FILTRAGEAPPARIEMENTUNIQUE_HPP_


#include <map>
#include <set>
#include <utility>
#include <vector>


//=============================================================
//Classe FiltreAppariementUnique
// Filtrage des appariements en verifiant par aller retour que deux points distincts ne sont pas apparies a un meme point
//=============================================================
class FiltreAppariementUnique{
 protected:
  bool _doubloninterdit;
 public:
  //Constructeur / Destructeur
 FiltreAppariementUnique(const bool doubloninterdit=false):_doubloninterdit(doubloninterdit){};
  virtual ~FiltreAppariementUnique(){}

  //Accesseur
  const bool doubloninterdit() const{return _doubloninterdit;}
  bool & doubloninterdit(){return _doubloninterdit;}
  
  //Fonctions
  template<class T>
    void filtre(std::vector<T> & pts1, std::vector<T> & pts2) const{
    FiltreAppariementUnique::FiltrageAppariementUnique(pts1,pts2,_doubloninterdit);
  }
  template<class T>
    void operator() (std::vector<T> & pts1, std::vector<T> & pts2) const{
    filtre(pts1,pts2);
  }


  //Fonctions statics

  //------------------------------------------------------------------
  //Effectue un filtrage des points faux en verifiant l'unicite de l'appariement
  //------------------------------------------------------------------
  template<class T>
  static void FiltrageAppariementUnique(std::vector<T> & pts1, std::vector<T> & pts2, const bool doubloninterdit=false){
    if(pts1.empty() || pts2.empty()){return;}
    typedef std::pair<double,double> tKey;
    typedef std::pair<tKey,bool> tPartner;//first partner seen, and true if several distinct partners
    std::vector<T> ptstmp1,ptstmp2;
    std::vector<bool> avirer(pts1.size(),false);
    if(doubloninterdit){//a pair is removed if one of its points was already seen at a previous index
      std::set<tKey> vu1,vu2;
      for(unsigned int n=0;n<pts1.size();n++){
	bool d1=!vu1.insert(tKey(pts1[n].X(),pts1[n].Y())).second;
	bool d2=!vu2.insert(tKey(pts2[n].X(),pts2[n].Y())).second;
	if(d1 || d2){avirer[n]=true;}
      }
    }else{//a pair is removed if one of its points is matched to several distinct points of the other side
      std::map<tKey,tPartner> part1,part2;
      for(unsigned int n=0;n<pts1.size();n++){
	tKey k1(pts1[n].X(),pts1[n].Y());
	tKey k2(pts2[n].X(),pts2[n].Y());
	typename std::map<tKey,tPartner>::iterator i1=part1.insert(std::make_pair(k1,tPartner(k2,false))).first;
	if(i1->second.first!=k2){i1->second.second=true;}
	typename std::map<tKey,tPartner>::iterator i2=part2.insert(std::make_pair(k2,tPartner(k1,false))).first;
	if(i2->second.first!=k1){i2->second.second=true;}
      }
      for(unsigned int n=0;n<pts1.size();n++){
	if(part1[tKey(pts1[n].X(),pts1[n].Y())].second || part2[tKey(pts2[n].X(),pts2[n].Y())].second){avirer[n]=true;}
      }
    }
    for(unsigned int n=0;n<pts1.size();n++){
      if(avirer[n]){continue;}
      ptstmp1.push_back(pts1[n]);
      ptstmp2.push_back(pts2[n]);
    }
    pts1=ptstmp1;
    pts2=ptstmp2;
  }


  //------------------------------------------------------------------
  //Supprime simplement les doublons
  //------------------------------------------------------------------
  template<class T>
  static void FiltrageDoublons(std::vector<T> & pts1, std::vector<T> & pts2){
    if(pts1.empty() || pts2.empty()){return;}
    FiltreAppariementUnique::FiltrageAppariementUnique(pts1,pts2,true);
  }


};


#endif
