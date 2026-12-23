#include "MMVII_Topo.h"
#include "MMVII_PhgrDist.h"
#include "../BundleAdjustment/BundleAdjustment.h"
#include "cMMVII_Appli.h"
#include <algorithm>

namespace MMVII
{

void cMMVII_BundleAdj::InitItereTopo()
{
    if (mTopo)
    {
        mTopo->FromData(mPhProj);
        mTopo->AddToSys(mSetIntervUK); //after all is created
    }
}


cBA_Topo::cBA_Topo
(cPhotogrammetricProject *aPhProj, cMMVII_BundleAdj *aBA)  :
    mPhProj  (aPhProj),
    mBA(aBA),
    mTopoObsType2equation
    {
        {eTopoObsType::eDist, EqTopoDist(true,1,true)},
        {eTopoObsType::eHz,   EqTopoHz(true,1,true)},
        {eTopoObsType::eZen,  EqTopoZen(true,1,true)},
        {eTopoObsType::eDX,   EqTopoDX(true,1,true)},
        {eTopoObsType::eDY,   EqTopoDY(true,1,true)},
        {eTopoObsType::eDZ,   EqTopoDZ(true,1,true)},
        {eTopoObsType::eDH,   EqTopoDH(true,1,true)},
        //{eTopoObsType::eDist, EqDist3D(true,1)},
        //{eTopoObsType::eDistParam, EqDist3DParam(true,1)},
    },
    mNbTopoParams (0),
    mNbTopoObs (0),
    mNbGCPConstraints (0),
    mNbSetContraints (0),
    mIsReady(false),
    mSysCo(nullptr)
{
#ifdef VERBOSE_TOPO
    for (auto& [_, aEq] : mTopoObsType2equation)
        aEq->SetDebugEnabled(true);
#endif

    if (aPhProj)
    {
        for (auto & aInFile: aPhProj->ReadTopoMes())
        {
            std::string aPost = Postfix(aInFile,'.',true);
            if (UCaseEqual(aPost,"obs"))
            {
                mAllTopoDataIn.InsertCompObsFile( aPhProj->DPTopoMes().FullDirIn() + aInFile );
            } else if (UCaseEqual(aPost,"xml") || UCaseEqual(aPost,"json")) {
                cTopoData aTopoData;
                aTopoData.FromFile( aPhProj->DPTopoMes().FullDirIn() + aInFile );
                mAllTopoDataIn.InsertTopoData(aTopoData);
            }
        }
        mSysCo = mPhProj->CurSysCoGCP(true); // may accept no SysCo if no verticalization
        if (!mSysCo)
            mSysCo = cSysCo::MakeSysCo("LocalNONE");
    } else {
        // no PhProj: this is a bench, topodata will be added later
        mSysCo = cSysCo::MakeSysCo("RTL*45*0*0*+proj=latlong");
    }
}

cBA_Topo::~cBA_Topo()
{
    clear();
}

void cBA_Topo::clear()
{
    mAllPts.clear();
    std::for_each(mAllObsSets.begin(), mAllObsSets.end(), [](auto s){ delete s; });
    mAllObsSets.clear();
    mIsReady = false;
}

void cBA_Topo::findPtsUnknowns(cPhotogrammetricProject *aPhProj)
{
    for (auto & [aName, aTopoPt] : getAllPts())
    {
        aTopoPt.findUK(*mBA, aPhProj);
    }
}

void cBA_Topo::ToFile(const std::string & aName) const
{
    cTopoData aTopoData(this);
    aTopoData.ToFile(aName);
}


void cBA_Topo::AddPointsFromDataToGCP(cPhotogrammetricProject *aPhProj)
{
    // fill every ObsSet types
    if (!mAllTopoDataIn.mObsSetSimple.mObs.empty())
    {
        auto aSet = make_TopoObsSet<cTopoObsSetSimple>(this);
        mAllObsSets.push_back(aSet);
        for (auto & aObsData: mAllTopoDataIn.mObsSetSimple.mObs)
        {
            aSet->addObs(aObsData.mType, this, aObsData.mPtsNames, aObsData.mMeasures,
                         aObsData.mSigmas);
        }
    }
    for (auto & aSetData: mAllTopoDataIn.mAllObsSetStations)
    {
        auto aSet = make_TopoObsSet<cTopoObsSetStation>(this);
        mAllObsSets.push_back(aSet);
        aSet->setOriStatus(aSetData.mStationOriStat); //< fill specific to this type of set
        for (auto & aObsData: aSetData.mObs)
        {
            aSet->addObs(aObsData.mType, this, aObsData.mPtsNames, aObsData.mMeasures,
                         aObsData.mSigmas);
        }
    }

    std::set<std::string> aAllPointsNames; //< will create cTopoPoints for all points refered to in observations
    for (const auto & aSet: mAllObsSets)
        for (const auto & aObs: aSet->getAllObs())
            for (const auto & aName: aObs->getPointNames())
                aAllPointsNames.insert(aName);

    for (auto & aPointName: aAllPointsNames)
    {
        mAllPts[aPointName] = cTopoPoint(aPointName);
    }

    mAllTopoDataIn.clear(); // if this function is called again, nothing more to add
    
    if (!mBA)
        return;
    cBA_GCP & aBA_GCP = mBA->getGCP();

    // add new points to GCP
    std::set<std::string> aAllPointsNamesNotFound;
    for (auto & aPointName: aAllPointsNames)
    {
        bool found = false;
        for (auto &aMesGCP: aBA_GCP.getMesGCP().MesGCP())
        {
            if (aMesGCP.mNamePt == aPointName)
            {
               found = true;
               break;
            }
        }
        if ((!found)&& aPhProj && aPhProj->IsOriInDirInit())
        {
            for (auto & aCamPC: mBA->VSCPC())
            {
                if (aCamPC->NameImage()==aPointName)
                {
                    found = true;
                    break;
                }
            }
        }
        if (!found)
            aAllPointsNamesNotFound.insert(aPointName);
    }

    cMes3DDirInfo * aMes3DDirInfo = aBA_GCP.mAllMes3DDirInfo.empty()?
                                       nullptr:aBA_GCP.mAllMes3DDirInfo.front();

    for (auto & aPointName: aAllPointsNamesNotFound)
    {
        auto aMes3D = cMes1Gnd3D(cPt3dr::Dummy(), aPointName);
        aMes3D.mMesDirInfo = aMes3DDirInfo;
        aBA_GCP.getMesGCP().Add1GCP( aMes3D ); // points non-init
    }

    // init uk/obs info
    mNbTopoObs =0;
    for (auto &obsSet: mAllObsSets)
        for (auto & obs: obsSet->getAllObs())
            mNbTopoObs += obs->getMeasures().size();
    mNbTopoParams = 0;
    mNbGCPConstraints = 0;
    for (const auto & aSet: mAllObsSets)
        mNbTopoParams += aSet->getNbParams();

    for (unsigned int i=0; i<aBA_GCP.getMesGCP().MesGCP().size(); ++i )
    {
        mNbTopoParams += 3; // TODO: count only GCPs with topo mes ?
        mNbGCPConstraints += aBA_GCP.getMesGCP().MesGCP()[i].Sigma2IsInit()?3:0;
    }
}

void cBA_Topo::FromData(cPhotogrammetricProject *aPhProj)
{
    findPtsUnknowns(aPhProj);

    // initialization
    tryInitAll();

    // check that everything is initialized
    std::string aPtsNamesUninit="";
    for (auto& [aName, aTopoPt] : mAllPts)
    {
        if (!aTopoPt.isInit())
            aPtsNamesUninit += aName + " ";
    }
    MMVII_INTERNAL_ASSERT_User(aPtsNamesUninit.empty(), eTyUEr::eUnClassedError,
                               "Error: Initialization has failed for points: "+aPtsNamesUninit)
    for (auto & aSet: mAllObsSets)
    {
        MMVII_INTERNAL_ASSERT_User(aSet->isInit(), eTyUEr::eUnClassedError,
                                   "Error: Obs Set initialization failed: \""+aSet->getObs(0)->toString()+"\"")
    }
    mIsReady = true;
}


void cBA_Topo::print()
{
    StdOut() << "Points:\n";
    for (auto& [aName, aTopoPt] : mAllPts)
        StdOut() << " - "<<aTopoPt.toString()<<"\n";
    StdOut() << "ObsSets:\n";
    for (auto &obsSet: mAllObsSets)
        StdOut() << " - "<<obsSet->toString()<<"\n";
    printObs(false);
}

void cBA_Topo::printObs(bool withDetails)
{
    for (auto &obsSet: mAllObsSets)
        for (auto & obs: obsSet->getAllObs())
        {
            if (withDetails)
                StdOut() << obs->toString()<< "\n";
        }
    StdOut()  << Color::argument << " *[Topo]: " << Color::end
              << Color::descr << " AvgResNorm="  << Color::end<< mAvgTopoResNorm
               << Color::descr << " NbObs="  << Color::end<<  mNbTopoObs
               << Color::descr << " NbConstr="  << Color::end<< mNbSetContraints + mNbGCPConstraints
              << "\n";
            // << " (" << mNbTopoObs + mNbSetContraints + mNbGCPConstraints <<  " obs)\n";
}

std::vector<cTopoObs*> cBA_Topo::GetObsPoint(std::string aPtName) const
{
    std::vector<cTopoObs*> aVectObs;
    for (auto &obsSet: mAllObsSets)
        for (auto & obs: obsSet->getAllObs())
        {
            auto & aVectObsPtNames = obs->getPointNames();
            if (std::find(aVectObsPtNames.begin(), aVectObsPtNames.end(), aPtName) != aVectObsPtNames.end())
                aVectObs.push_back(obs);
        }
    return aVectObs;
}

void cBA_Topo::AddToSys(cSetInterUK_MultipleObj<tREAL8> & aSetInterUK)
{
    MMVII_INTERNAL_ASSERT_strong(mIsReady,"cBA_Topo is not ready");
    for (auto& anObsSet: mAllObsSets)
        aSetInterUK.AddOneObj(anObsSet);
}

bool cBA_Topo::mergeUnknowns()
{
    bool ok = true;
    for (auto &set: mAllObsSets)
    {
        switch (set->getType()) {
        case eTopoObsSetType::eSimple:
            break;
        case eTopoObsSetType::eStation:
            break;
        case eTopoObsSetType::eNbVals:
            MMVII_INTERNAL_ERROR("unknown obs set type")
        }
    }
    return ok;
}


void cBA_Topo::makeConstraints(cResolSysNonLinear<tREAL8> &aSys)
{
    mNbSetContraints = 0;
    for (auto &set: mAllObsSets)
        mNbSetContraints += set->makeConstraints(aSys);
}

cCalculator<double>*  cBA_Topo::getEquation(eTopoObsType tot) const {
    auto eq = mTopoObsType2equation.find(tot);
    if (eq != mTopoObsType2equation.end())
        return mTopoObsType2equation.at(tot);
    else
    {
        MMVII_INTERNAL_ERROR("unknown equation for obs type")
        return nullptr;
    }
}

const cTopoPoint & cBA_Topo::getPoint(std::string name) const
{
    if (mAllPts.count(name)==0)
    {
        MMVII_INTERNAL_ASSERT_User(false, eTyUEr::eUnClassedError, "Error: unknown point "+name)
    }
    return mAllPts.at(name);
}

/**  In a bundle adjusment its current that some variable are "hard" frozen, i.e they are
 *   considered as constant.  We could write specific equation, but generally it's more
 *   economic (from software devlopment) to just indicate this frozen part to the system.
 *
 *   Here the frozen unknown are the poses of the master camera of each bloc because the
 *   calibration is purely relative
 *
 */
void cBA_Topo::SetFrozenAndSharedVars(cResolSysNonLinear<tREAL8> & aSys)
{
     // create unknowns for all stations
     mergeUnknowns(); //
     makeConstraints(aSys);
}

void cBA_Topo::AddTopoEquations(cResolSysNonLinear<tREAL8> & aSys)
{
    mAvgTopoResNorm = 0.0;
    for (auto &obsSet: mAllObsSets)
        for (size_t i=0;i<obsSet->nbObs();++i)
        {
            cTopoObs* obs = obsSet->getObs(i);
            auto equation = getEquation(obs->getType());
            aSys.CalcAndAddObs(equation, obs->getIndices(), obs->getVals(), obs->getWeights());
#ifdef VERBOSE_TOPO
                StdOut() << obs->toString() << "      " ;
#endif
            tREAL8 aObsLen = obs->getLength();
            for (unsigned int i=0; i<obs->getMeasures().size();++i)
            {
                double residual = equation->ValComp(0,i);
                obs->getResiduals().at(i) = residual;
                double residual_norm = residual/obs->getTopoSigmas()[i].getTotalSigma(*obs, aObsLen);
#ifdef VERBOSE_TOPO
                StdOut() << "  resid: " << residual_norm << " ";
#endif
                mAvgTopoResNorm += Square(residual_norm);
            }
#ifdef VERBOSE_TOPO
            StdOut() << "\n";
#endif
        }
    // add residuals from GCP constraints
    cBA_GCP & aBA_GCP = mBA->getGCP();
    for (size_t i=0; i<aBA_GCP.getMesGCP().MesGCP().size(); ++i)
    {
        auto & aMesGCP = aBA_GCP.getMesGCP().MesGCP()[i];
        if (aMesGCP.Sigma2IsInit() && aBA_GCP.getGCP_UK()[i])
        {
            auto aDiffPt = aMesGCP.mPt - aBA_GCP.getGCP_UK()[i]->Pt();
            double residual_norm_sq = 0;
            if (aMesGCP.SigmasXYZ().x()>0)
                residual_norm_sq += Square(aDiffPt.x()/aMesGCP.SigmasXYZ().x());
            if (aMesGCP.SigmasXYZ().y()>0)
                residual_norm_sq += Square(aDiffPt.y()/aMesGCP.SigmasXYZ().y());
            if (aMesGCP.SigmasXYZ().z()>0)
                residual_norm_sq += Square(aDiffPt.z()/aMesGCP.SigmasXYZ().z());
            mAvgTopoResNorm += residual_norm_sq;
        }
    }

    mAvgTopoResNorm = sqrt(mAvgTopoResNorm/mNbTopoObs);
    //mSigma0 = sqrt(mSigma0/(mNbTopoObs + mNbGCPConstraints + mNbSetContraints - mNbTopoParams));
    //StdOut()<<"mNbTopoObs="<<mNbTopoObs<<" mNbGCPConstraints="<<mNbGCPConstraints
    //          <<" mNbSetContraints="<<mNbSetContraints<<" mNbTopoParams="<<mNbTopoParams<<"\n";
}

bool cBA_Topo::tryInitAll()
{
    for (auto & aSet: mAllObsSets)
        aSet->initialize(); // to get origin point for stations

    // get all stations ordered by origin to optimize research
    mAllStations.clear();
    for (auto & aSet: mAllObsSets)
    {
        if (aSet->getType() ==  eTopoObsSetType::eStation)
        {
            cTopoObsSetStation* set = dynamic_cast<cTopoObsSetStation*>(aSet);
            if (!set)
                MMVII_INTERNAL_ERROR("error set type")
            mAllStations[set->getPtOrigin()].push_back(set);
        }
    }

    // get all obs from simple stations in both directions
    mAllSimpleObs.clear();
    for (auto & aSet: mAllObsSets)
    {
        if (aSet->getType() ==  eTopoObsSetType::eSimple)
        {
            cTopoObsSetSimple* set = dynamic_cast<cTopoObsSetSimple*>(aSet);
            if (!set)
                MMVII_INTERNAL_ERROR("error set type")
            for (auto &aObs:set->getAllObs())
            {
                if (aObs->getPointNames().size()==2)
                {
                    // those 2-point obs are recorded for both points
                    mAllSimpleObs[&getPoint(aObs->getPointName(0))].push_back( aObs );
                    mAllSimpleObs[&getPoint(aObs->getPointName(1))].push_back( aObs );
                }
            }
        }
    }

    int aNbUninit=0;
    for (auto & aSet: mAllObsSets)
        if (!aSet->isInit())
            ++aNbUninit;
    for (auto& [aName, aTopoPt] : mAllPts)
        if (!aTopoPt.isInit())
            ++aNbUninit;
    int aPreviousNbUninit = aNbUninit + 1; // kickstart

    while (aPreviousNbUninit>aNbUninit)
    {
#ifdef VERBOSE_TOPO
        StdOut() << "tryInitAll: " << aNbUninit << " to init.\n";
#endif

        for (auto& [aName, aTopoPt] : mAllPts)
            if (!aTopoPt.isInit())
                tryInit(aTopoPt, mAllStations, mAllSimpleObs);
        for (auto & aSet: mAllObsSets)
            if (!aSet->isInit())
                aSet->initialize();

        aPreviousNbUninit = aNbUninit;
        aNbUninit = 0;
        for (auto & aSet: mAllObsSets)
            if (!aSet->isInit())
                ++aNbUninit;
        for (auto& [aName, aTopoPt] : mAllPts)
            if (!aTopoPt.isInit())
                ++aNbUninit;
    }
    return aNbUninit==0;
}

bool cBA_Topo::tryInit(cTopoPoint & aPtToInit, tStationsMap &stationsMap, tSimpleObsMap &allSimpleObs)
{
    if (aPtToInit.isInit())
        return true;
#ifdef VERBOSE_TOPO
    StdOut() << "tryInit: " << aPtToInit.getName() <<".\n";
#endif
    bool ok =    tryInit3Obs1Station(aPtToInit)
              || tryInitVertStations(aPtToInit)
                 ;
#ifdef VERBOSE_TOPO
    if (ok)
        StdOut() << "init coords: " << *aPtToInit.getPt() <<"\n";
#endif
    if (ok) // init coords for BA_GCP, not only uk
        for (auto & aMesGCP : mBA->getGCP().getMesGCP().MesGCP())
            if (aMesGCP.mNamePt==aPtToInit.getName())
                aMesGCP.mPt = *aPtToInit.getPt();
    return ok;
}

//-------------------------------------------------------------------

void BenchTopoComp1example(const std::pair<cTopoData, cSetMesGnd3D>& aBenchData, tREAL4 targetResNorm)
{
    double aLVM = 0.;
    int aNbIter = 15;

    cMMVII_BundleAdj  aBA(nullptr);
    aBA.setVerbose(false);
    aBA.AddTopo();
    cBA_Topo * aTopo = aBA.getTopo();
    aTopo->mAllTopoDataIn.InsertTopoData(aBenchData.first);

    cSetMesGnd3D aMesGCP3Dtmp = aBenchData.second;
    cMes3DDirInfo * aMes3DDirInfo = cMes3DDirInfo::addMes3DDirInfo(aBA.getGCP(), "in","out",1.0,true);
    aBA.AddGCP3D(aMes3DDirInfo, aMesGCP3Dtmp, false);
    aTopo->AddPointsFromDataToGCP(nullptr);
    //here no 2d mes, fake it
    cMes2DDirInfo * aMes2DDirInfo = cMes2DDirInfo::addMes2DDirInfo(aBA.getGCP(), "in",cStdWeighterResidual());
    cSetMesPtOf1Im aSetMesPtOf1Im;
    aBA.AddGCP2D(aMes2DDirInfo, aSetMesPtOf1Im, nullptr, eLevelCheck::NoCheck);

    aBA.Iterate(aNbIter, aLVM);

    aTopo->ToFile(cMMVII_Appli::TmpDirTestMMVII()+"bench-out.json");

    MMVII_INTERNAL_ASSERT_bench(std::abs(aTopo->AvgTopoResNorm()-targetResNorm)<1e-5,
                                "TopoComp ResNorm final: "+std::to_string(aTopo->AvgTopoResNorm())
                                    +" vs "+std::to_string(targetResNorm));
}

void BenchTopoComp(cParamExeBench & aParam)
{
    if (! aParam.NewBench("TopoComp")) return;

    BenchTopoComp1example(cTopoData::createEx1(), 0.353553); // actuial sigma0 is 0.70711, but here we test only topo residuals, without gcp residuals
    BenchTopoComp1example(cTopoData::createEx3(), 0.582652); // sigma0 1.00918
    BenchTopoComp1example(cTopoData::createEx4(), 0.);

    //std::cout<<"Bench Topo finished."<<std::endl;
    aParam.EndBench();
    return;
}


};

