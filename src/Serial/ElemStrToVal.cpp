#include "MMVII_DeclareCste.h"
#include "MMVII_Tpl_ElemStrToVal.h"

/** \file uti_e2string.cpp
    \brief Implementation enum <=> string conversion

    Probably sooner or later this file will be generated
automatically. Waiting for that, I do it quick and dirty
by hand.
*/


namespace MMVII
{
    /* =========================================== */
    /*                                             */
    /*              cE2Str<TypeEnum>               */
    /*                                             */
    /* =========================================== */


// This part must be redefined for each
template<> cE2Str<eOpAff>::tMapE2Str cE2Str<eOpAff>::mE2S
           {
                           {eOpAff::ePlusEq,"+="},
                           {eOpAff::eMulEq,"*="},
                           {eOpAff::eMinusEq,"-="},
                           {eOpAff::eEq,"="},
                           {eOpAff::eReset,"=0"}
           };


template<> cE2Str<eModeImaDepth>::tMapE2Str cE2Str<eModeImaDepth>::mE2S
           {
               {eModeImaDepth::eZGround,"ZGround"},
               {eModeImaDepth::ePlaneSweep,"PlaneSweep"},
               {eModeImaDepth::eSphere,"Sphere"}
           };

template<> cE2Str<eStepOriRelPipeline>::tMapE2Str cE2Str<eStepOriRelPipeline>::mE2S
           {
               {eStepOriRelPipeline::eSelectSets,"SelectSet"},
               {eStepOriRelPipeline::eOriPairs,"OriPairs"},
               {eStepOriRelPipeline::eOriTriplets,"OriTriplet"},
               {eStepOriRelPipeline::eOriAll,"OriAll"}
           };


template<> cE2Str<eProjPC>::tMapE2Str cE2Str<eProjPC>::mE2S
           {
               {eProjPC::eStenope,"Stenope"},
               {eProjPC::eFE_EquiDist,"FE_EquiDist"},
               {eProjPC::eFE_EquiSolid,"FE_EquiSolid"},
               {eProjPC::eStereoGraphic,"StereoGraphic"},
               {eProjPC::eOrthoGraphic,"OrthoGraphic"},
               {eProjPC::eEquiRect,"EquiRect"}
           };

template<> cE2Str<eSysCo>::tMapE2Str cE2Str<eSysCo>::mE2S
           {
               {eSysCo::eProj,"Proj"},
               {eSysCo::eLEuc,"LEuc"},
               {eSysCo::eRTL,"RTL"},
               {eSysCo::eGeoC,"GeoC"},
               {eSysCo::eLocalSys,"Local"}
           };



template<> cE2Str<eTopoObsSetType>::tMapE2Str cE2Str<eTopoObsSetType>::mE2S
           {
                {eTopoObsSetType::eSimple,"Simple"},
                {eTopoObsSetType::eStation,"Station"},
                //{eTopoObsSetType::eDistParam,"DistParam"},
           };

template<> cE2Str<eTopoObsType>::tMapE2Str cE2Str<eTopoObsType>::mE2S
           {
                {eTopoObsType::eHz,"Hz"},
                {eTopoObsType::eZen,"Zen"},
                {eTopoObsType::eDist,"Dist"},
                {eTopoObsType::eDX,"DX"},
                {eTopoObsType::eDY,"DY"},
                {eTopoObsType::eDZ,"DZ"},
                {eTopoObsType::eDH,"DH"},
                //{eTopoObsType::eDistParam,"DistParam"},
           };

template<> cE2Str<eTopoStOriStat>::tMapE2Str cE2Str<eTopoStOriStat>::mE2S
           {
                {eTopoStOriStat::eTopoStOriContinue,"#NEW"},
                {eTopoStOriStat::eTopoStOriFixed,"#FIX"},
                {eTopoStOriStat::eTopoStOriVert,"#VERT"},
                {eTopoStOriStat::eTopoStOriBasc,"#BASC"},
           };


template<> cE2Str<eTySC>::tMapE2Str cE2Str<eTySC>::mE2S
           {
                           {eTySC::NonInit,"NONE"},
                           {eTySC::US,"unordered"},
           };


template<> cE2Str<eTA2007>::tMapE2Str cE2Str<eTA2007>::mE2S
           {
                {eTA2007::DirProject,"DP"},
                {eTA2007::FileDirProj,"FDP"},
                {eTA2007::FileImage,"Im"},
                {eTA2007::FileTLS,"TLSScan"},
                {eTA2007::FileCloud,"Cloud"},
                {eTA2007::FileTLSImport,"TLSImport"},
                {eTA2007::FileDmp,"Dmp"},
                {eTA2007::File3DRegion,"3DReg"},
                {eTA2007::FileTagged,"FileTagged"},
                {eTA2007::FileTxt,"FileText"},
                {eTA2007::FileAny,"FileAny"},
                {eTA2007::FolderAny,"FolderAny"},

                {eTA2007::MPatFile,"MPF"},
                {eTA2007::Orient,"Ori"},
                {eTA2007::OriTriplet,"OriTriplet"},
                {eTA2007::RadiomData,"RadData"},
                {eTA2007::RadiomModel,"RadModel"},
                {eTA2007::MeshDev,"MeshDev"},
                {eTA2007::Mask,"Mask"},
                {eTA2007::MetaData,"MetaData"},
                {eTA2007::ObjMesInstr,"ObjMesInstr"},
                {eTA2007::ObjCoordWorld,"ObjCoordWorld"},
                {eTA2007::TieP,"TieP"},
                {eTA2007::MulTieP,"MulTieP"},
                {eTA2007::SiftKey,"SiftKey"},
                {eTA2007::InstrBlock,"InstrBlock"},
                {eTA2007::RigBlock,"RigBlock"},
                {eTA2007::Clino,"Clino"},
                {eTA2007::TypeInstr,"Instrum"},
                {eTA2007::MeasureClino,"MeasureClino"},
                {eTA2007::TLS,"TLS"},
                {eTA2007::OriRel,"OriRel"},
                {eTA2007::Topo,"Topo"},
                {eTA2007::SysCo,"SysCo"},
                {eTA2007::Input,"In"},
                {eTA2007::Output,"Out"},
                {eTA2007::OptionalExist,"OptEx"},
                {eTA2007::PatParamCalib,"ParamCalib"},
                {eTA2007::Interpol,"Interpol"},
                {eTA2007::AddCom,"AddCom"},
                {eTA2007::AllowedValues,"Allowed"},
                {eTA2007::Internal,"##Intern"},
                {eTA2007::Tuning,"##Tune"},
                {eTA2007::ExternalCall,"##ExternalCall"},
                {eTA2007::Global,"##Glob"},
                {eTA2007::Shared,"##Shar"},
                {eTA2007::CanRepeat,"##CanRepeat"},
                {eTA2007::HDV,"##HDV"},
                {eTA2007::ISizeV,"##ISizeV"},
                {eTA2007::XmlOfTopTag,"##XmlOfTopTag"},
                {eTA2007::Range,"##Range"},
                {eTA2007::FFI,"FFI"}
           };

template<> cE2Str<eApF>::tMapE2Str cE2Str<eApF>::mE2S
           {
                {eApF::ManMMVII,"ManMMVII"},
                {eApF::Project,"Project"},
                {eApF::Test,"Test"},
                {eApF::ImProc,"ImProc"},
                {eApF::Radiometry,"Radiometry"},
                {eApF::Ori,"Ori"},
                {eApF::Clino,"Clino"},
                {eApF::SysCo,"SysCo"},
                {eApF::BlockInstr,"BlockInstr"},
                {eApF::Match,"Match"},
                {eApF::GCP,"GCP"},
                {eApF::Lines,"Lines"},
                {eApF::TieP,"TieP"},
                {eApF::TiePLearn,"TiePLearn"},
                {eApF::Cloud,"Cloud"},
                {eApF::CodedTarget,"CodedTarget"},
                {eApF::Topo,"Topo"},
                {eApF::Simul,"Simul"},
                {eApF::NoGui,"NoGui"},
                {eApF::Perso,"Perso"}
           };


template<> cE2Str<eApDT>::tMapE2Str cE2Str<eApDT>::mE2S
           {
                {eApDT::Ori,"Ori"},
                {eApDT::Clino,"Clino"},
                {eApDT::PCar,"PCar"},
                {eApDT::TieP,"TieP"},
                {eApDT::BlockInstr,"BlockInstr"},
                {eApDT::ObjMesInstr,"ObjMesInstr"},
                {eApDT::ObjCoordWorld,"ObjCoordWorld"},
                {eApDT::Lines,"Lines"},
                {eApDT::Image,"Image"},
                {eApDT::Orient,"Orient"},
                {eApDT::SysCo,"SysCo"},
                {eApDT::Radiom,"Radiom"},
                {eApDT::Ply,"Ply"},
                {eApDT::MMVIICloud,"MMVIICloud"},
                {eApDT::TLS,"TLS"},
                {eApDT::Topo,"Topo"},
                {eApDT::None,"None"},
                {eApDT::ToDef,"ToDef"},
                {eApDT::Console,"Console"},
                {eApDT::Xml,"Xml"},
                {eApDT::Csv,"Csv"},
                {eApDT::FileSys,"FileSys"},
                {eApDT::Media,"Media"},
           };


template<> cE2Str<eTyNums>::tMapE2Str cE2Str<eTyNums>::mE2S
           {
                {eTyNums::eTN_INT1,"INT1"},
                {eTyNums::eTN_U_INT1,"U_INT1"},
                {eTyNums::eTN_INT2,"INT2"},
                {eTyNums::eTN_U_INT2,"U_INT2"},
                {eTyNums::eTN_INT4,"INT4"},
                {eTyNums::eTN_U_INT4,"U_INT4"},
                {eTyNums::eTN_INT8,"INT8"},
                {eTyNums::eTN_REAL4,"REAL4"},
                {eTyNums::eTN_REAL8,"REAL8"},
                {eTyNums::eTN_REAL16,"REAL16"},
                {eTyNums::eTN_UnKnown,"Unknown"}
           };


template<> cE2Str<eTyUEr>::tMapE2Str cE2Str<eTyUEr>::mE2S
           {
                {eTyUEr::eCreateDir,"MkDir"},
                {eTyUEr::eDirInDoesntExist,"DirInDoesntExist"},
                {eTyUEr::eDirInDoesntExist,"DirInDoesntExist"},
                {eTyUEr::eLVM_NoConstraint,"LVM_NoConstraint"},
                {eTyUEr::eLVM_SchurNoConstraint,"LVM_SchurrNoConstraint"},
                {eTyUEr::eForceGauge,"ForceGauge"},
                {eTyUEr::eUnExpectedEmptyData,"UnexpetedEmptyData"},
                {eTyUEr::eRemoveFile,"RmFile"},
                {eTyUEr::eEmptyPattern,"EmptyPattern"},
                {eTyUEr::eBadPattern,"BadPattern"},
                {eTyUEr::eBadXmlTopTag,"XmlTopTag"},
                {eTyUEr::eParseBadClose,"ParseBadClose"},
                {eTyUEr::eJSonBadPunct,"JSonBadPunct"},
                {eTyUEr::eBadFileSetName,"FileSetN"},
                {eTyUEr::eBadFileRelName,"FileRelN"},
                {eTyUEr::eOpenFile,"OpenFile"},
                {eTyUEr::eWriteFile,"WriteFile"},
                {eTyUEr::eReadFile,"ReadFile"},
                {eTyUEr::eBadBool,"BadBool"},
                {eTyUEr::eBadInt,"BadInt"},
                {eTyUEr::eBadDegreeDist,"BadDegreeDist"},
                {eTyUEr::eBadEnum,"BadEnum"},
                {eTyUEr::eMulOptParam,"MultOptP"},
                {eTyUEr::eBadOptParam,"BadOptP"},
                {eTyUEr::eInsufNbParam,"InsufP"},
                {eTyUEr::eIntervWithoutSet,"IntWithoutS"},
                {eTyUEr::eTooBig4NbDigit,"TooBig4NbDigit"},
                {eTyUEr::eNoModeInEditRel,"NoModeInEditRel"},
                {eTyUEr::eMultiModeInEditRel,"MultiModeInEditRel"},
                {eTyUEr::e2PatInModeLineEditRel,"2PatInModeLineEditRel"},
                {eTyUEr::eParseError,"ParseError"},
                {eTyUEr::eBadDimForPt,"BadDimension4Pts"},
                {eTyUEr::eBadDimForBox,"BadDimension4Box"},
                {eTyUEr::eBadSize4Vect,"BadSize4Vector"},
                {eTyUEr::eMultiplePostfix,"MultiplePostifx"},
                {eTyUEr::eBadPostfix,"BadPostifx"},
                {eTyUEr::eNoAperture,"NoAperture"},
                {eTyUEr::eNoFocale,"NoFocale"},
                {eTyUEr::eNoFocaleEqui35,"NoFocaleEqui35"},
                {eTyUEr::eNoNumberPixel,"NoNumberPixel"},
                {eTyUEr::eNoCameraName,"NoCameraName"},
                {eTyUEr::eNoTiePOrEquiv,"NoTieP_MulTiep_ObjMesInstr"},
                {eTyUEr::eMultipleTargetInOneImage,"MultipleTargetInOneImage,"},
                {eTyUEr::eSysCo,"SysCo"},
                {eTyUEr::eConstraintsError,"ConstraintsError"},
                {eTyUEr::eUnClassedError,"UnClassedError"}
           };


template<> cE2Str<eTyInvRad>::tMapE2Str cE2Str<eTyInvRad>::mE2S
           {
                {eTyInvRad::eTVIR_ACGR,"eTVIR_ACGR"},
                {eTyInvRad::eTVIR_ACGT,"eTVIR_ACGT"},
                {eTyInvRad::eTVIR_ACR0,"eTVIR_ACR0"},
                {eTyInvRad::eTVIR_Curve,"eTVIR_Curve"}
           };

template<> cE2Str<eTyPyrTieP>::tMapE2Str cE2Str<eTyPyrTieP>::mE2S
           {
                {eTyPyrTieP::eTPTP_Init,"Init"},
                {eTyPyrTieP::eTPTP_LaplG,"LaplG"},
                {eTyPyrTieP::eTPTP_Corner,"Corner"},
                {eTyPyrTieP::eTPTP_OriNorm,"OriNorm"}
           };

template<> cE2Str<eModeEpipMatch>::tMapE2Str cE2Str<eModeEpipMatch>::mE2S
           {
                {eModeEpipMatch::eMEM_MMV1,"MMV1"},
                {eModeEpipMatch::eMEM_PSMNet,"PSMNet"},
                {eModeEpipMatch::eMEM_NoMatch,"NoMatch"}
           };

template<> cE2Str<eModeGeom>::tMapE2Str cE2Str<eModeGeom>::mE2S
    {
        {eModeGeom::eGEOM_DEPTH,"DEPTH"},
        {eModeGeom::eGEOM_EPIP,"EPIP"}
    };


template<> cE2Str<eTyUnitAngle>::tMapE2Str cE2Str<eTyUnitAngle>::mE2S
           {
                {eTyUnitAngle::eUA_radian,"radian"},
                {eTyUnitAngle::eUA_degree,"degree"},
                {eTyUnitAngle::eUA_gon,"gon"},
                {eTyUnitAngle::eUA_DMgon,"DMgon"}
           };

template<> cE2Str<eTyClino>::tMapE2Str cE2Str<eTyClino>::mE2S
           {
                {eTyClino::ePendulum,"Pendulum"},
                {eTyClino::eSpring,"Spring"}
           };

template<> cE2Str<eTypeDBCam>::tMapE2Str cE2Str<eTypeDBCam>::mE2S
           {
                {eTypeDBCam::eLocalFolder,"LocalFolder"},
                {eTypeDBCam::eLocalUser,"LocalUser"},
                {eTypeDBCam::eLocalMVVI,"LocalMMVII"},
                {eTypeDBCam::eGlobalMMVII,"GlobalMMVII"}
           };

template<> cE2Str<eDistrVirTPs>::tMapE2Str cE2Str<eDistrVirTPs>::mE2S
    {
        {eDistrVirTPs::e5Pts,"5Pts"},
        {eDistrVirTPs::e9Pts,"9Pts"},
        {eDistrVirTPs::e27Pts,"27Pts"}
    };

template<> cE2Str<eTriCandPool>::tMapE2Str cE2Str<eTriCandPool>::mE2S
    {
        {eTriCandPool::eAllOriTri,"AllOriTri"},
        {eTriCandPool::eCycleSel,"CycleSel"}
    };

template<> cE2Str<eModeFusionData>::tMapE2Str cE2Str<eModeFusionData>::mE2S
           {
                {eModeFusionData::eMerge,"Merge"},
                {eModeFusionData::eOverWrite,"OverWrite"},
                {eModeFusionData::eDoNothing,"DoNothing"},
                {eModeFusionData::eError,"Error"}
           };


template<> cE2Str<eTyInstr>::tMapE2Str cE2Str<eTyInstr>::mE2S
           {
                {eTyInstr::eCamera,"Camera"},
                {eTyInstr::eClino,"Clino"},
                {eTyInstr::eGNSS,"GNSS"},
                {eTyInstr::eIMU,"IMU"},
                {eTyInstr::eTarget,"Target"},
           };

template<> cE2Str<eModeTestPropCov>::tMapE2Str cE2Str<eModeTestPropCov>::mE2S
           {
                {eModeTestPropCov::eMTPC_MatCovRFix  ,"MatCovRFix"},
                {eModeTestPropCov::eMTPC_SomL2RUk    ,"SomL2RUk"},
                {eModeTestPropCov::eMTPC_PtsRFix     ,"PtsRFix"},
                {eModeTestPropCov::eMTPC_PtsRUk      ,"PtsRUk"}
           };



template<> cE2Str<eModeSignSIFT>::tMapE2Str cE2Str<eModeSignSIFT>::mE2S
           {
                {eModeSignSIFT::eMixed,"Mixed"},
                {eModeSignSIFT::eSplit,"Splited"},
                {eModeSignSIFT::eOnlyMax,"OnlyMax"},
                {eModeSignSIFT::eOnlyMin,"OnlyMin"}
           };

template<> cE2Str<eTypeMap2D>::tMapE2Str cE2Str<eTypeMap2D>::mE2S
           {
                {eTypeMap2D::eTrans,"Trans"},
                {eTypeMap2D::eHomot,"Homot"},
                {eTypeMap2D::eRot,"Rot"},
                {eTypeMap2D::eSim,"Sim"},
                {eTypeMap2D::eAffine,"Affine"},
                {eTypeMap2D::eHomogr,"Homogr"}
           };

template<> cE2Str<eModePaddingEpip>::tMapE2Str cE2Str<eModePaddingEpip>::mE2S
           {
                {eModePaddingEpip::eMPE_NoPad,"NoPad"},
                {eModePaddingEpip::eMPE_PxPos,"PxPos"},
                {eModePaddingEpip::eMPE_PxNeg,"PxNeg"},
                {eModePaddingEpip::eMPE_SzEq,"SzEq"}
           };

template<> cE2Str<eDCTFilters>::tMapE2Str cE2Str<eDCTFilters>::mE2S
           {
                {eDCTFilters::eSym,"Sym"},
                {eDCTFilters::eBin,"Bin"},
                {eDCTFilters::eRad,"Rad"},
                {eDCTFilters::eGrad,"Grad"}
           };


template<> cE2Str<eTyCodeTarget>::tMapE2Str cE2Str<eTyCodeTarget>::mE2S
           {
                {eTyCodeTarget::eIGNIndoor,"IGNIndoor"},
                {eTyCodeTarget::eIGNDroneSym,"IGNDroneSym"},
                {eTyCodeTarget::eIGNDroneTop,"IGNDroneTop"},
                {eTyCodeTarget::eCERN,"CERN"}
           };

template<> cE2Str<eModResBund>::tMapE2Str cE2Str<eModResBund>::mE2S
           {
                {eModResBund::eAngle,"Angle"},
                {eModResBund::eProduct,"Product"},
                {eModResBund::eDist12,"Dist12"},
                {eModResBund::eAng12,"Ang12"},
                {eModResBund::eDet12,"Det12"},
                {eModResBund::eLinDet12,"LinDet12"}
           };
bool ModResBund_IsMode12(eModResBund aMode)
{
    return  ((int) aMode >= (int) eModResBund::eDist12) && ((int) aMode <= (int) eModResBund::eDet12) ;
}
bool ModResBund_IsModeGen(eModResBund aMode)
{
    return  ((int) aMode <= (int) eModResBund::eProduct) ;
}

int NbPtsOfDistrib(eDistrVirTPs aType)
{
    switch (aType)
    {
    case eDistrVirTPs::e5Pts : return 5; break;
    case eDistrVirTPs::e9Pts : return 9; break;
    case eDistrVirTPs::e27Pts : return 27; break;
    default : MMVII_INTERNAL_ERROR("NbPtsOfDistrib: unhandled eDistrVirTPs value");
    }

    return 0.0;
}

template<> cE2Str<eMTDIm>::tMapE2Str cE2Str<eMTDIm>::mE2S
           {
                {eMTDIm::eFocalmm,"Focalmm"},
                {eMTDIm::eFocalEqui35,"FocalEqui35"},
                {eMTDIm::eFocalPix,"FocalPix"},
                {eMTDIm::ePPPix,"PPPix"},
                {eMTDIm::eAperture,"Aperture"},
                {eMTDIm::eModelCam,"ModelCam"},
                {eMTDIm::eNbPixel,"NbPix"},
                {eMTDIm::eAdditionalName,"AdditionalName"}
           };

template<> cE2Str<eFormatExtern>::tMapE2Str cE2Str<eFormatExtern>::mE2S
           {
                {eFormatExtern::eMMV1,"MMV1"},
                {eFormatExtern::eMeshRoom,"MeshRoom"},
                {eFormatExtern::eColmap,"Colmap"}
           };


template<> cE2Str<eTypeSensor>::tMapE2Str cE2Str<eTypeSensor>::mE2S
           {
                {eTypeSensor::eCenP,"CenP"},
                {eTypeSensor::eRPC,"RPC"}
           };

template<> cE2Str<eFormatSensor>::tMapE2Str cE2Str<eFormatSensor>::mE2S
           {
                {eFormatSensor::eMMVII_CenP,"MMVII_CenP"},
                {eFormatSensor::eDimap_RPC,"Dimap_RPC"}
           };

template<> cE2Str<eModeSSR>::tMapE2Str cE2Str<eModeSSR>::mE2S
           {
                {eModeSSR::eSSR_LsqDense      , "LsqDense"},
                {eModeSSR::eSSR_LsqNormSparse , "LsqNormSparse"},
                {eModeSSR::eSSR_LsqSparseGC   , "LsqSparseGC"},
                {eModeSSR::eSSR_L1Barrodale   , "L1Barrodale"}
           };

template<> cE2Str<eImatchCrit>::tMapE2Str cE2Str<eImatchCrit>::mE2S
           {
                {eImatchCrit::eDifRad, "DifRad"},
                {eImatchCrit::eCensus, "Census"},
                {eImatchCrit::eCorrel, "Correl"}
           };

template<> cE2Str<eTargetDistanceEstim>::tMapE2Str cE2Str<eTargetDistanceEstim>::mE2S
    {
        {eTargetDistanceEstim::eNoDist, "NoDist"},
        {eTargetDistanceEstim::eRawDist, "RawDist"},
        {eTargetDistanceEstim::ePlaneEstim, "PlaneEstim"}
    };

template<> cE2Str<eModeWeighter>::tMapE2Str cE2Str<eModeWeighter>::mE2S
    {
        //{eModeWeighter::eExpl, "Expl"},
        {eModeWeighter::eStd, "Std"},
        {eModeWeighter::eLin, "Lin"}
    };




template<> cE2Str<eTypeSerial>::tMapE2Str cE2Str<eTypeSerial>::mE2S
           {
                {eTypeSerial::exml,"xml"},
                {eTypeSerial::exml2,"xml2"},
                {eTypeSerial::edmp,"dmp"},
                {eTypeSerial::etxt,"txt"},
                {eTypeSerial::etagt,"tagt"},
                {eTypeSerial::ejson,"json"},
                {eTypeSerial::ecsv,"csv"}
           };

template<> cE2Str<eTAAr>::tMapE2Str cE2Str<eTAAr>::mE2S
           {
                {eTAAr::eStd,"Std"},
                {eTAAr::eSzCont,"SzCont"},
                {eTAAr::eFixTabNum,"FixTabNum"},
                {eTAAr::ePtxd,"Ptxd"},
                {eTAAr::eCont,"Cont"},
                {eTAAr::eElemCont,"ElemC"},
                {eTAAr::eMap,"Map"},
                {eTAAr::ePairMap,"PairM"},
                {eTAAr::eKeyMap,"KeyM"},
                {eTAAr::eValMap,"ValM"},
                {eTAAr::eUndef,"???"}
           };


template<> cE2Str<eModeCaracMatch>::tMapE2Str cE2Str<eModeCaracMatch>::mE2S
           {
                {eModeCaracMatch::eMS_CQ1,"MS_CQ1"},
                {eModeCaracMatch::eMS_CQ2,"MS_CQ2"},
                {eModeCaracMatch::eMS_CQ3,"MS_CQ3"},
                {eModeCaracMatch::eMS_CQ4,"MS_CQ4"},
                {eModeCaracMatch::eMS_CQW,"MS_CQW"},
                {eModeCaracMatch::eMS_CQA,"MS_CQA"},
             //---------------------------------------
                {eModeCaracMatch::eMS_Cen1,"MS_Cen1"},
                {eModeCaracMatch::eMS_Cen2,"MS_Cen2"},
                {eModeCaracMatch::eMS_Cen3,"MS_Cen3"},
                {eModeCaracMatch::eMS_Cen4,"MS_Cen4"},
                {eModeCaracMatch::eMS_CenW,"MS_CenW"},
                {eModeCaracMatch::eMS_CenA,"MS_CenA"},
             //---------------------------------------
                {eModeCaracMatch::eMS_Cor1,"MS_Cor1"},
                {eModeCaracMatch::eMS_Cor2,"MS_Cor2"},
                {eModeCaracMatch::eMS_Cor3,"MS_Cor3"},
                {eModeCaracMatch::eMS_Cor4,"MS_Cor4"},
                {eModeCaracMatch::eMS_CorW,"MS_CorW"},
                {eModeCaracMatch::eMS_CorA,"MS_CorA"},
             //---------------------------------------
                {eModeCaracMatch::eMS_WorstCorrel2,"MS_WorstCor2"},
                {eModeCaracMatch::eMS_WorstCorrel3,"MS_WorstCor3"},
                {eModeCaracMatch::eMS_BestCorrel2,"MS_BestCor2"},
                {eModeCaracMatch::eMS_BestCorrel3,"MS_BestCor3"},
                {eModeCaracMatch::eMS_BestCorrel4,"MS_BestCor4"},
                {eModeCaracMatch::eMS_BestCorrel5,"MS_BestCor5"},
             //---------------------------------------
                {eModeCaracMatch::eMS_BestCQ2,"MS_BestCQ2"},
                {eModeCaracMatch::eMS_BestCQ3,"MS_BestCQ3"},
                {eModeCaracMatch::eMS_WorstCQ2,"MS_WorstCQ2"},
                {eModeCaracMatch::eMS_WorstCQ3,"MS_WorstCQ3"},
                {eModeCaracMatch::eMS_WorstCQ4,"MS_WorstCQ4"},
                {eModeCaracMatch::eMS_WorstCQ5,"MS_WorstCQ5"},
             //---------------------------------------
                {eModeCaracMatch::eMS_CornW180,"MS_CornW180"},
                {eModeCaracMatch::eMS_CornW90 ,"MS_CornW90"},
             //---------------------------------------
                {eModeCaracMatch::eMS_MinStdDev1,"MS_MinStdDev1"},
                {eModeCaracMatch::eMS_MinStdDev2,"MS_MinStdDev2"},
                {eModeCaracMatch::eMS_MinStdDev3,"MS_MinStdDev3"},
                {eModeCaracMatch::eMS_MinStdDev4,"MS_MinStdDev4"},
                {eModeCaracMatch::eMS_MinStdDevW,"MS_MinStdDevW"},

      // -----########## NORMALIZED IMAGES ##############

             //---------------------------------------
                {eModeCaracMatch::eNI_DifGray,"NI_DifGray"},
                {eModeCaracMatch::eNI_MinGray,"NI_MinGray"},

             //---------------------------------------
                {eModeCaracMatch::eNI_Diff1,"NI_Diff1"}, // 5
                {eModeCaracMatch::eNI_Diff2,"NI_Diff2"},
                {eModeCaracMatch::eNI_Diff3,"NI_Diff3"},
                {eModeCaracMatch::eNI_Diff5,"NI_Diff5"},
                {eModeCaracMatch::eNI_Diff7,"NI_Diff7"},

      // -----########## STD IMAGES ##############

             //---------------------------------------
                {eModeCaracMatch::eSTD_Cor1,"STD_Cor1"}, // 5 + 4 = 9
                {eModeCaracMatch::eSTD_Cor2,"STD_Cor2"},
                {eModeCaracMatch::eSTD_Cor3,"STD_Cor3"},
                {eModeCaracMatch::eSTD_Cor4,"STD_Cor4"},

             //---------------------------------------
                {eModeCaracMatch::eSTD_NCCor1,"STD_NCCor1"}, // 9 + 4 = 13
                {eModeCaracMatch::eSTD_NCCor2,"STD_NCCor2"},
                {eModeCaracMatch::eSTD_NCCor3,"STD_NCCor3"},
                {eModeCaracMatch::eSTD_NCCor4,"STD_NCCor4"},

             //---------------------------------------
                {eModeCaracMatch::eSTD_Diff1,"STD_Diff1"}, // 13 + 5 = 18
                {eModeCaracMatch::eSTD_Diff2,"STD_Diff2"},
                {eModeCaracMatch::eSTD_Diff3,"STD_Diff3"},
                {eModeCaracMatch::eSTD_Diff5,"STD_Diff5"},
                {eModeCaracMatch::eSTD_Diff7,"STD_Diff7"},

             //---------------------------------------
                {eModeCaracMatch::eSTD_CQ2,"STD_CQ2"},  // 18 + 4 = 22
                {eModeCaracMatch::eSTD_CQ4,"STD_CQ4"},
                {eModeCaracMatch::eSTD_CQ6,"STD_CQ6"},
                {eModeCaracMatch::eSTD_CQ8,"STD_CQ8"},

             //---------------------------------------
                {eModeCaracMatch::eSTD_Cen2,"STD_Cen2"},  // 22 + 4 = 26
                {eModeCaracMatch::eSTD_Cen4,"STD_Cen4"},
                {eModeCaracMatch::eSTD_Cen6,"STD_Cen6"},
                {eModeCaracMatch::eSTD_Cen8,"STD_Cen8"}

           };


/****************************  BENCH **************************/

/// Bench enum, template

template<class TypeEnum> void TplBenchEnum()
{
   for (int aK=0 ; aK<int(TypeEnum::eNbVals) ; aK++)
   {
       TypeEnum anE = (TypeEnum) aK;
       const std::string & aStr = E2Str(anE);
       TypeEnum anE2 = Str2E<TypeEnum>(aStr);
       MMVII_INTERNAL_ASSERT_always(int(anE2)==aK,"TplBenchEnum");
   }
}

/// Bench enum
void BenchEnum(cParamExeBench & aParam)
{
    if (! aParam.NewBench("Enum")) return;

    TplBenchEnum<eModeImaDepth>();

    TplBenchEnum<eStepOriRelPipeline>();

    TplBenchEnum<eProjPC>();
    TplBenchEnum<eSysCo>();
    TplBenchEnum<eTopoObsSetType>();
    TplBenchEnum<eTopoObsType>();
    TplBenchEnum<eTopoStOriStat>();
    TplBenchEnum<eOpAff>();
    TplBenchEnum<eTySC>();
    TplBenchEnum<eTA2007>();
    TplBenchEnum<eTyUEr>();
    TplBenchEnum<eTyNums>();
    TplBenchEnum<eTyInvRad>();
    TplBenchEnum<eTyPyrTieP>();
    TplBenchEnum<eModeEpipMatch>();
    TplBenchEnum<eModeTestPropCov>();
    TplBenchEnum<eModePaddingEpip>();
    TplBenchEnum<eModeSignSIFT>();
    TplBenchEnum<eTypeMap2D>();
    TplBenchEnum<eModeCaracMatch>();
    TplBenchEnum<eDCTFilters>();
    TplBenchEnum<eTyCodeTarget>();
    TplBenchEnum<eModResBund>();
    TplBenchEnum<eTypeSerial>();
    TplBenchEnum<eTAAr>();
    TplBenchEnum<eMTDIm>();
    TplBenchEnum<eTypeSensor>();
    TplBenchEnum<eFormatSensor>();
    TplBenchEnum<eModeSSR>();
    TplBenchEnum<eImatchCrit>();
    TplBenchEnum<eTargetDistanceEstim>();
    TplBenchEnum<eModeWeighter>();
    TplBenchEnum<eTyClino>();
    TplBenchEnum<eTypeDBCam>();
    TplBenchEnum<eTyInstr>();
    TplBenchEnum<eTyCodeTarget>();
    TplBenchEnum<eTriCandPool>();


    aParam.EndBench();
}



/* ========================== */
/*             ::             */
/* ========================== */


std::string  Name4Help(const tSemA2007 & aSem)
{
   if (int(aSem.Type()) < int(eTA2007::AddCom))
   {
      return E2Str(aSem.Type()) + aSem.Aux();
   }

   return "";
}


/* ========================== */
/*       cHeaderSectionArg   */
/* ========================== */

cHeaderSectionArg::cHeaderSectionArg(const std::string & aComment,bool isGlobMMVII ) :
    mComment (aComment),
    mGlobMMVII (isGlobMMVII)
{
}

const  std::string & cHeaderSectionArg::GetComment() const
{
    return mComment;
}

bool cHeaderSectionArg::GlobMMVII() const {return mGlobMMVII;}

/* ========================== */
/*          cSpecOneArg2007   */
/* ========================== */

const std::vector<tSemA2007>   cSpecOneArg2007::TheEmptySem;

cSpecOneArg2007::cSpecOneArg2007(const std::string & aName,const std::string & aCom,const tAllSemPL & aVPL) :
    mName  (aName),
    mCom   (aCom),
    mSemPL (aVPL)
{
    //if (mSemPL.cES_PropertyList)
    ReInit();
    if (HasType(eTA2007::Output))
    {
     //   StdOut() << "cSpecOneArg2007::cSpecOneArg2 :" << mName << "\n"; getchar();
    }
}

cSpecOneArg2007::~cSpecOneArg2007()
{
}

void cSpecOneArg2007::ReInit()
{
    mNbMatch = 0;
}

void cSpecOneArg2007::AddSemantics(const tSemA2007PL& aSemPL)
{
    tAllSemPL aAllSem = SemPL();
    const auto & aNewSem = aSemPL.AllPairs();
    aAllSem.insert(aAllSem.end(),aNewSem.begin(),aNewSem.end());
    mSemPL = tSemA2007PL(aAllSem);
}

void cSpecOneArg2007::SetComment(const std::string& aCom)
{
    mCom = aCom;
}
void cSpecOneArg2007::SetName(const std::string& aName)
{
    mName = aName;
}



std::string  cSpecOneArg2007::Name4Help() const
{
    std::string aRes;
    int aNb=0;
    for (const auto & aSem : SemPL())
    {
        std::string aStr = MMVII::Name4Help(aSem);
        if (aStr!="")
        {
            if (aNb==0)
                aRes = " [";
            else
                aRes = aRes + ",";
            aRes = aRes + aStr;
            aNb++;
        }
    }
    if (aNb!=0)
        aRes += "]";
    return aRes;
}


void cSpecOneArg2007::SetHeadSep(const cHeaderSectionArg & aHead)
{
    MMVII_INTERNAL_ASSERT_strong(!mHeadSep.has_value(),"Multiple cSpecOneArg2007::SetHeadSep");
    mHeadSep = aHead;
}

bool cSpecOneArg2007::HasHeadSep() const
{
    return mHeadSep.has_value();
}

const cHeaderSectionArg&  cSpecOneArg2007::GetHeadSep() const
{
    MMVII_INTERNAL_ASSERT_strong(mHeadSep.has_value(),"No cSpecOneArg2007::GetHeadSep");
    return mHeadSep.value();
}


std::list<std::string>  cSpecOneArg2007::AddComs() const
{
    std::list<std::string> aRes;
    for (const auto & aSem : SemPL())
    {
        if (aSem.Type()== eTA2007::AddCom)
            aRes.push_back(aSem.Aux());
        if (aSem.Type()== eTA2007::AllowedValues)
            aRes.push_back("Allowed values for this enum:" + aSem.Aux() + "");
        if (aSem.Type()== eTA2007::Range)
            aRes.push_back("Allowed values range:" + aSem.Aux());
    }
    return aRes;
}


void cSpecOneArg2007::IncrNbMatch()
{
    mNbMatch++;
}

int  cSpecOneArg2007::NbMatch () const
{
    return mNbMatch;
}

const cSpecOneArg2007::tAllSemPL & cSpecOneArg2007::SemPL() const
{
    return mSemPL.AllPairs();
}

bool cSpecOneArg2007::HasType(const eTA2007 & aType,std::string * aValue) const
{
    for (const auto & aSem : SemPL())
    {
        if (aSem.Type() == aType)
        {
            if (aValue)
                *aValue =  aSem.Aux();
            return true;
        }
    }

    return false;
}

const std::string  & cSpecOneArg2007::Name() const
{
    return mName;
}

const std::string  & cSpecOneArg2007::Value() const
{
    return mValue;
}

const std::string  & cSpecOneArg2007::Com() const
{
    return mCom;
}

void  cSpecOneArg2007::InitParam(const std::string & aStr, bool aFirstInit)
{
    mValue = aStr;
    V_InitParam(aStr, aFirstInit);
}


/* ============================ */
/*          cCollecSpecArg2007  */
/* ============================ */

cCollecSpecArg2007 & cCollecSpecArg2007::operator << (const cHeaderSectionArg& aComment)
{
    // It's likely that the use doesnt want the second command overwriting the previous
    MMVII_INTERNAL_ASSERT_always(!mWaitingHeadSA.has_value(),"Succesive comment in cCollecSpecArg2007");
    mWaitingHeadSA = aComment;
    return *this;
}
void cCollecSpecArg2007::CheckNoWaitingHeadSA() const
{
    MMVII_INTERNAL_ASSERT_always(!mWaitingHeadSA.has_value(),"a header was not used, in CheckNoWaitingHeadSA");
}



cCollecSpecArg2007 & cCollecSpecArg2007::operator << (tPtrArg2007 aVal)
{
    if (mWaitingHeadSA.has_value())
    {
        aVal->SetHeadSep(mWaitingHeadSA.value());
        mWaitingHeadSA.reset();
    }
    mV.push_back(aVal);
    return *this;
}

cCollecSpecArg2007 & cCollecSpecArg2007::operator << (cCollecSpecArg2007& aCSA)
{
   MMVII_INTERNAL_ASSERT_always(this==&aCSA," cCollecSpecArg2007::operator << (cCollecSpecArg2007&)");
    return *this;
}


/*
cCollecSpecArg2007 & cCollecSpecArg2007::operator << (const std::string & aComment)
{
    mVComm.push_back({mV.size(),aComment});
    return *this;
}
*/

cCollecSpecArg2007::cCollecSpecArg2007()
{
}

size_t cCollecSpecArg2007::size() const
{
   return mV.size();
}

tPtrArg2007 cCollecSpecArg2007::operator [] (int aK) const
{
   return mV.at(aK);
}

void cCollecSpecArg2007::clear()
{
   mV.clear();
}

tVecArg2007 & cCollecSpecArg2007::Vec(){   return mV;}
const tVecArg2007 & cCollecSpecArg2007::Vec() const {   return mV;}


MACRO_INSTANTIATE_ARG2007(char)
MACRO_INSTANTIATE_ARG2007(size_t)
MACRO_INSTANTIATE_ARG2007(int)
MACRO_INSTANTIATE_ARG2007(double)
MACRO_INSTANTIATE_ARG2007(bool)
MACRO_INSTANTIATE_ARG2007(std::string)
MACRO_INSTANTIATE_ARG2007(std::vector<std::string>)
MACRO_INSTANTIATE_ARG2007(std::vector<std::vector<std::string>>)
MACRO_INSTANTIATE_ARG2007(std::vector<int>)
MACRO_INSTANTIATE_ARG2007(std::vector<double>)
MACRO_INSTANTIATE_ARG2007(std::vector<cPt2di>)
MACRO_INSTANTIATE_ARG2007(cPt2di)
MACRO_INSTANTIATE_ARG2007(cPt2dr)
MACRO_INSTANTIATE_ARG2007(cPt3di)
MACRO_INSTANTIATE_ARG2007(cPt3dr)
MACRO_INSTANTIATE_ARG2007(cBox2di)
MACRO_INSTANTIATE_ARG2007(cBox2dr)
MACRO_INSTANTIATE_ARG2007(cBox3di)
MACRO_INSTANTIATE_ARG2007(cBox3dr)




/**
    This file contains the implemenation of conversion between strings and
   atomic and some non atomic object
*/

void ExceptionOrError(bool ExceptionOnError, eTyUEr aType,
                      const std::string &aMes) {
    if (ExceptionOnError)
        throw StrIOException(aMes);
    MMVII_UserError(aType, aMes);
}

/* ==================================== */
/*                                      */
/*         Atomic native type           */
/*  bool, int, double, std::string      */
/*                                      */
/* ==================================== */

// ================  bool ==============================================

template <>  std::string cStrIO<bool>::ToStr(const bool & anI)
{
    return  anI ? "true" : "false";
}
template <>  bool cStrIO<bool>::FromStr(const std::string & aStr, bool ExceptionOnError)
{
    if ((aStr=="1") || UCaseEqual(aStr,"true")) return true;
    if ((aStr=="0") || UCaseEqual(aStr,"false")) return false;

    ExceptionOrError(ExceptionOnError,eTyUEr::eBadBool,"Bad value for boolean :["+aStr+"]");

    return false;
}

template <>  std::string cStrIO<bool>::msNameType() { return "bool"; }

// ================  char ==============================================

template <>  std::string cStrIO<char>::ToStr(const char & anI)
{

    std::string aStrI;
    aStrI += anI;
    return   aStrI ;
}
template <>  std::string cStrIO<void*>::ToStr(void* const & aPtr)
{
    std::ostringstream aOss;
    aOss << aPtr;
    return aOss.str();
}
template <>  char cStrIO<char>::FromStr(const std::string & aStr, bool ExceptionOnError)
{
    if (aStr.size()!=1) {
        ExceptionOrError(ExceptionOnError,eTyUEr::eUnClassedError,"String size shoul be 1 for char create");
    }

    return aStr[0];
}

template <>  std::string cStrIO<char>::msNameType() { return "char";}



// ================  size_t ==============================================

template <>  std::string cStrIO<size_t>::ToStr(const size_t & aSz)
{
    return std::to_string(aSz);
}
template <>  size_t cStrIO<size_t>::FromStr(const std::string & aStr, bool ExceptionOnError)
{
    // can be convenient that empty string correspond to zero
    if (aStr.empty())
        return 0;
    size_t aSz;
    int aNb= sscanf(aStr.c_str(),"%zu",&aSz);

    if (aNb == 0) {
        ExceptionOrError(ExceptionOnError,eTyUEr::eBadInt,"String ["+ aStr +"] is not a valid size_t");
    }
    return aSz;
}
template <>  std::string cStrIO<size_t>::msNameType() { return "size_t";}


// ================  int ==============================================

bool  StringIsIntOk(const std::string & aStr)
{
    int anI;
    int aNb= sscanf(aStr.c_str(),"%d",&anI);

    return aNb!=0;
}

template <>  std::string cStrIO<int>::ToStr(const int & anI)
{
    return std::to_string(anI);
}
template <>  int cStrIO<int>::FromStr(const std::string & aStr, bool ExceptionOnError)
{
    // can be convenient that empty string correspond to zero
    if (aStr.empty())
        return 0;
    int anI;
    int aNb= sscanf(aStr.c_str(),"%d",&anI);

    if (aNb == 0) {
        ExceptionOrError(ExceptionOnError,eTyUEr::eBadInt,"String ["+ aStr +"] is not a valid int");
    }
    return anI;
}

bool IsStrInt(const std::string & aStr)
{
    int anI;
    int aNb= sscanf(aStr.c_str(),"%d",&anI);
    return aNb != 0;
}

template <>  std::string cStrIO<int>::msNameType()   { return  "int"; }
template <>  std::string cStrIO<tINT2>::msNameType() { return "int2"; }
template <>  std::string cStrIO<tU_INT1>::msNameType() { return "u_int1";}
template <>  std::string cStrIO<tREAL4>::msNameType()  { return "float";}


std::string ToStr(int aVal, int aSzMin) {
    std::string aRes = ToStr(std::abs(aVal));
    while (int(aRes.size()) < aSzMin)
        aRes = "0" + aRes;
    if (aVal < 0)
        aRes = "-" + aRes;
    return aRes;
}

std::string ToStrIntFixNbDigit(const std::string & aName,int aNbDigit)
{
   return   ToStr(cStrIO<int>::FromStr(aName),aNbDigit);
}


/*
std::string  ToS_NbDigit(int aNb,int aNbDig,bool AcceptOverFlow)
{
   std::string aRes = ToS(aNb);
   int aSz = (int)aRes.size();
   if ((!AcceptOverFlow) && (aSz>aNbDig))
   {
       MMVII_INTERNAL_ASSERT_user(eTyUEr::eTooBig4NbDigit,"Pas assez de digit dans ToStringNBD")
   }
   for (;aSz<aNbDig ; aSz++)
   {
       aRes = "0" + aRes;
   }
   return aRes;
}
*/


// ================  double ==============================================

static std::vector<size_t> The_VecPrecTxtSerial = {15};
static bool The_FixedFloatTxtSerial = true;
void PushPrecTxtSerial(size_t aPrec) { The_VecPrecTxtSerial.push_back(aPrec); }
void PopPrecTxtSerial() { The_VecPrecTxtSerial.pop_back(); }
void SetFixedFloatTxtSerial(bool aFixed) { The_FixedFloatTxtSerial = aFixed; }


template <>  std::string cStrIO<double>::ToStr(const double & aD)
{
    if (int(aD) == aD) return cStrIO<int>::ToStr (int(aD));

    std::ostringstream out;
    out.precision(The_VecPrecTxtSerial.back());
    if (The_FixedFloatTxtSerial)
        out << std::fixed;
    out << aD;

    std::string aRes = std::move(out).str();

    if (aRes.back() != '0') return aRes;

    int aL = aRes.size()-1;

    while ((aL>=0) && (aRes[aL] == '0'))
        aL--;

    std::string aNewRes = aRes.substr(0,aL+1);

    if (RelativeSafeDifference(aD,FromStr(aNewRes)) < 1e-10)
        return aNewRes;

    return aRes;
    /*
   sprintf(BufStrIO,"%lf",aD);
   return BufStrIO;
    */
    // return std::to_string(aD);
}
template <>  double cStrIO<double>::FromStr(const std::string & aStr, bool ExceptionOnError)
{
    double anI;
    int aNb = sscanf(aStr.c_str(),"%lf",&anI);
    if (aNb == 0) {
        ExceptionOrError(ExceptionOnError,eTyUEr::eBadInt,"String ["+ aStr +"] is not a valid double");
    }
    return anI;
}
template <>  std::string cStrIO<double>::msNameType() { return "double";}

std::string FixDigToStr(double aSignedVal,int aNbDig)
{
    std::string aFormat = "%."+ToS(aNbDig) + "f";
    char aBuf[100];
    snprintf(aBuf,sizeof(aBuf),aFormat.c_str(),aSignedVal);
    return aBuf;
}

std::string FixDigToStr(double aSignedVal,int aNbBef,int aNbAfter)
{
    std::string aFormat = "%0" + ToS(aNbBef+aNbAfter+1) + "."+ToS(aNbAfter) + "f";
    char aBuf[100];
    snprintf(aBuf,sizeof(aBuf),aFormat.c_str(),aSignedVal);
    return aBuf;
}

std::string ResidualToStr(tREAL8 aRes)
{
    // can certainly do better using all optio, of sprintf
    std::string aStr = FixDigToStr(aRes,1,3);
    if (aRes<1)
    {
    }
    else if (aRes<10)
        aStr =  FixDigToStr(aRes,1,2);
    else if (aRes<100)
        aStr =  FixDigToStr(aRes,1,1);
    else
        aStr =  FixDigToStr(aRes,1,0);

    return aStr;
}


// ================  double ==============================================

template <>  std::string cStrIO<tREAL16>::ToStr(const tREAL16 & aD)
{
    return cStrIO<tREAL8>::ToStr((tREAL8) (aD));
}

template <>  std::string cStrIO<tREAL4>::ToStr(const tREAL4 & aD)
{
    return cStrIO<tREAL8>::ToStr((tREAL8) (aD));
}


// ================  std::string ==============================================

template <>  std::string cStrIO<std::string>::ToStr(const std::string & aStr)
{
    return aStr;
}
template <>  std::string cStrIO<std::string>::FromStr(const std::string & aStr, bool)
{
    return aStr;
}

template <>  std::string cStrIO<std::string>::msNameType() { return "string";}


/* ==================================== */
/*                                      */
/*         std::vector<T>               */
/*                                      */
/* ==================================== */

//  4/12/2023 : "Big" modif by MPD to be abble to parse nested stuff like "[1,[2,3],4]" correctly

void Str2VecAlgo(const std::string & aStrGlob, bool ExceptionOnError,
                 const std::function<void(const std::string&, bool)>& f)
{
// StdOut() <<  "aStrGlobaStrGlobaStrGlob =" << aStrGlob << "\n";
   const char * aC=aStrGlob.c_str();
   if (*aC!='[') {
       ExceptionOrError(ExceptionOnError,eTyUEr::eParseError,"expected [ at beging of vect");
   }
   aC++;
   int aLevel = 1;  // level in the parenthesis language, if Lev>1 we dont consider [,] as poncutation
   std::string aStrV;
   while((*aC) && (aLevel!=0))
   {
       if (*aC==0)
       {
           ExceptionOrError(ExceptionOnError,eTyUEr::eParseError,"unexpected end of string while parsing " + aStrGlob);
       }
       // only level 1 "," are considered as separators
       else if ((*aC==',') && (aLevel==1))
       {
           f(aStrV,ExceptionOnError);
           aStrV="";
       }
       //  a "[" is an ordinary carater, just increase the level
       else if (*aC=='[')
       {
            aStrV.push_back(*aC);
            aLevel++;
       }
       //  a "]" may be or not an ordinary carater
       else if (*aC==']')
       {
            aLevel--; // always decrease the leve
            if (aLevel!=0) // if we are not closing the tab, its an ordinary car
                aStrV.push_back(*aC);
            else
            {
                // else it's the final ponctuation
                if (aStrV!="")
                    f(aStrV,ExceptionOnError);
                else
                {
                    // if last string  is "", we dont add it
                    // this allow [] -> {} instead of {""}
                    // [,] => {""}  ... see examples in Bench
                }
            }
       }
       else
       {
          aStrV.push_back(*aC);
       }

       aC++;
   }

   if (aLevel!=0) {
       ExceptionOrError(ExceptionOnError,eTyUEr::eParseError,"unexpected end of string , bad match in []");
   }
}



                          //   - - std::vector<Type>  - -

#define MACRO_INSTANTIATE_STRIO_VECT_TYPE(TYPE)\
template <>  std::string cStrIO<std::vector<TYPE>>::ToStr(const std::vector<TYPE>  & aV)\
{\
   return  Vect2Str(aV);\
}\
template <>  std::vector<TYPE> cStrIO<std::vector<TYPE> >::FromStr(const std::string & aStr, bool ExceptionOnError)\
{\
    return Str2Vec<TYPE>(aStr, ExceptionOnError);\
}\
template <>  std::string cStrIO<std::vector<TYPE>>::msNameType() { return  std::string("vector<") + cStrIO<TYPE>::msNameType() +  ">" ;}

MACRO_INSTANTIATE_STRIO_VECT_TYPE(std::string)
MACRO_INSTANTIATE_STRIO_VECT_TYPE(std::vector<std::string>)
MACRO_INSTANTIATE_STRIO_VECT_TYPE(int)
MACRO_INSTANTIATE_STRIO_VECT_TYPE(double)


std::vector<std::string> Str2VStr(const std::string & aS)
{
   return cStrIO<std::vector<std::string>>::FromStr(aS);
}


/*
template <>  std::string cStrIO<std::pair<std::string,std::string>>::ToStr(const std::pair<std::string,std::string>  & aV)
{
    std::string aS1 =  cStrIO<std::string>::ToStr(aV.first);
    std::string aS2 =  ToStr(aV.second);
    std::string aS12  = aS1+aS2;
    return  aS12;
}*/



//template <>  t2S cStrIO<t2S>::FromStr(const std::string & aStr, bool ExceptionOnError);
#define MACRO_INSTANTIATE_STRIO_PAIR_TYPE(TYPE1,TYPE2)\
template <>  std::string cStrIO<std::pair<TYPE1,TYPE2>>::ToStr(const std::pair<TYPE1,TYPE2>  & aV)\
{\
    std::string aS1 =  cStrIO<TYPE1>::ToStr(aV.first);\
    std::string aS2 =  cStrIO<TYPE2>::ToStr(aV.second);\
    std::string aS12  = aS1+aS2;\
    return  "["+ aS1+ "," +aS2+"]";\
}\
template <>  std::pair<TYPE1,TYPE2> cStrIO<std::pair<TYPE1,TYPE2>>::FromStr(const std::string & aStr, bool ExceptionOnError)\
{\
    std::vector<std::string> aV2S = cStrIO<std::vector<std::string>>::FromStr(aStr,ExceptionOnError);\
    if (aV2S.size()!=2)\
        ExceptionOrError(ExceptionOnError,eTyUEr::eUnClassedError,"Bad size for pair, got :"+ cStrIO<int>::ToStr(aV2S.size()));\
    TYPE1 aV1 = cStrIO<TYPE1>::FromStr(aV2S.at(0),ExceptionOnError);\
    TYPE2 aV2 = cStrIO<TYPE2>::FromStr(aV2S.at(1),ExceptionOnError);\
    return std::pair<TYPE1,TYPE2>(aV1,aV2);\
}\
template <>  std::string cStrIO<std::pair<TYPE1,TYPE2>>::msNameType() \
{ return  std::string("std::pair<") + cStrIO<TYPE1>::msNameType() + "," + cStrIO<TYPE2>::msNameType()+">" ;}



MACRO_INSTANTIATE_STRIO_PAIR_TYPE(std::string,std::string)
MACRO_INSTANTIATE_STRIO_PAIR_TYPE(std::string,tREAL8)


#define MACRO_INSTANTIATE_STRIO_MAP_TYPE(TYPE1,TYPE2)\
template <>  std::string cStrIO<std::map<TYPE1,TYPE2>>::ToStr(const std::map<TYPE1,TYPE2>  & aMap)\
{\
    std::vector<std::pair<TYPE1,TYPE2>> aVec(aMap.begin(),aMap.end());\
    return  Vect2Str(aVec);\
}\
template <>  std::map<TYPE1,TYPE2> cStrIO<std::map<TYPE1,TYPE2>>::FromStr(const std::string & aStr, bool ExceptionOnError)\
{\
   std::map<TYPE1,TYPE2>  aRes;\
   std::vector<std::string> aVStr = cStrIO<std::vector<std::string>>::FromStr(aStr,ExceptionOnError);\
   for (const auto aStr : aVStr)\
       aRes.insert( cStrIO<std::pair<TYPE1,TYPE2>>::FromStr(aStr));\
    return aRes;\
}\
template <>  std::string cStrIO<std::map<TYPE1,TYPE2>>::msNameType() \
{ return  std::string("std::map<") + cStrIO<TYPE1>::msNameType() + "," + cStrIO<TYPE2>::msNameType()+">" ;}


MACRO_INSTANTIATE_STRIO_MAP_TYPE(std::string,std::string)
MACRO_INSTANTIATE_STRIO_MAP_TYPE(std::string,tREAL8)

/* ==================================== */
/*                                      */
/*         StructuredArg                */
/*                                      */
/* ==================================== */

namespace StructuredArg
{

static std::string TrimFieldName(const std::string & aName)
{
    const auto aBegin = aName.find_first_not_of(" \t\n\r");
    if (aBegin == std::string::npos)
        return "";
    const auto anEnd = aName.find_last_not_of(" \t\n\r");
    return aName.substr(aBegin,anEnd-aBegin+1);
}

std::vector<std::string> FieldNames(const std::string & aNames)
{
    std::vector<std::string> aResult;
    size_t aBegin = 0;
    int aDepth = 0;
    for (size_t aK=0 ; aK<=aNames.size() ; ++aK)
    {
        const char aChar = (aK<aNames.size()) ? aNames[aK] : ' ';
        if ((aChar=='(') || (aChar=='{') || (aChar=='['))
            ++aDepth;
        else if ((aChar==')') || (aChar=='}') || (aChar==']'))
            --aDepth;
        else if (((aChar==',') || (aK==aNames.size())) && (aDepth==0))
        {
            aResult.push_back(TrimFieldName(aNames.substr(aBegin,aK-aBegin)));
            aBegin = aK + 1;
        }
    }
    return aResult;
}

void ApplyFieldSemantics(const tPtrArg2007 & aSpec,const cArg2007FieldSemantics & aFieldSem)
{
    MMVII_INTERNAL_ASSERT_always(aSpec,"FieldSem must follow a field in ARG2007_STRUCT_FIELDS");
    auto aSemPL = cSpecOneArg2007::tAllSemPL{};
    auto aCommentDone = false;
    for (const auto& aSem : aFieldSem.mValues)
    {
        MMVII_INTERNAL_ASSERT_always
        (
            aSem.Type() != eTA2007::CanRepeat,
            "CanRepeat is reserved to a top level argument, it cannot be used on the field ["
                + aSpec->Name() + "] of a structured argument"
        );
        if (aSem.Type() == eTA2007::AddCom  && ! aCommentDone)
        {
            aSpec->SetComment(aSem.Aux());
            aCommentDone = true;
        } else {
            aSemPL.push_back(aSem);
        }
        if (aSem.Type() == eTA2007::HDV)
        {
            aSpec->SetName(aSpec->Name() + "?");
        }
    }
    aSpec->AddSemantics(aSemPL);
}

} // namespace StructuredArg

/* ==================================== */
/*                                      */
/*         cPtxd                        */
/*                                      */
/* ==================================== */

                          //   - - cPtxd  - -


#define MACRO_INSTANTIATE_STRIO_CPTXD(TYPE,DIM)\
template <>  std::string cStrIO<cTplBox<TYPE,DIM> >::ToStr(const cTplBox<TYPE,DIM>  & aV)\
{\
  std::vector<TYPE> aVec;\
  for (int aD=0; aD<DIM; aD++) aVec.push_back(aV.P0()[aD]);\
  for (int aD=0; aD<DIM; aD++) aVec.push_back(aV.P1()[aD]);\
  return Vect2Str(aVec);\
}\
template <>  std::string cStrIO<cPtxd<TYPE,DIM> >::ToStr(const cPtxd<TYPE,DIM>  & aV)\
{\
  return Vect2Str(std::vector<TYPE>(aV.PtRawData(),aV.PtRawData()+cPtxd<TYPE,DIM>::TheDim));\
}\
template <>  cPtxd<TYPE,DIM> cStrIO<cPtxd<TYPE,DIM> >::FromStr(const std::string & aStr, bool ExceptionOnError)\
{\
    std::vector<TYPE> aV = cStrIO<std::vector<TYPE>>::FromStr(aStr,ExceptionOnError);\
    if (aV.size()!=DIM) {\
        ExceptionOrError(ExceptionOnError,eTyUEr::eBadDimForPt,\
             "Bad dimension for point, expect=" + MMVII::ToStr(DIM) + " Got=" + MMVII::ToStr(int(aV.size())) );\
    }\
    cPtxd<TYPE,DIM> aRes;\
    for (int aK=0 ; aK<DIM ; aK++)\
        aRes[aK] = aV[aK];\
    return aRes;\
}\
template <>  cTplBox<TYPE,DIM> cStrIO<cTplBox<TYPE,DIM> >::FromStr(const std::string & aStr, bool ExceptionOnError)\
{\
    std::vector<TYPE> aV = cStrIO<std::vector<TYPE>>::FromStr(aStr, ExceptionOnError);\
    if (aV.size()!=2*DIM) {\
        ExceptionOrError(ExceptionOnError,eTyUEr::eBadDimForBox,\
                        "Expect="+ MMVII::ToStr(2*DIM) + " Got=" + MMVII::ToStr(int(aV.size())));\
    }\
    cPtxd<TYPE,DIM> aP0,aP1;\
    for (int aK=0 ; aK<DIM ; aK++){\
        aP0[aK] = aV[aK];\
        aP1[aK] = aV[aK+DIM];\
    }\
    return cTplBox<TYPE,DIM>(aP0,aP1);\
}\
template <>  std::string cStrIO<cPtxd<TYPE,DIM> >::msNameType() { return  "cPtxd<" #TYPE ","  #DIM ">";}\
template <>  std::string cStrIO<cTplBox<TYPE,DIM> >::msNameType() { return "cTplBox<" #TYPE ","  #DIM ">";}\

MACRO_INSTANTIATE_STRIO_CPTXD(int,2)
MACRO_INSTANTIATE_STRIO_CPTXD(double,2)
MACRO_INSTANTIATE_STRIO_CPTXD(int,3)
MACRO_INSTANTIATE_STRIO_CPTXD(double,3)

MACRO_INSTANTIATE_STRIO_CPTXD(int,4)
MACRO_INSTANTIATE_STRIO_CPTXD(double,4)
MACRO_INSTANTIATE_STRIO_CPTXD(int,5)
MACRO_INSTANTIATE_STRIO_CPTXD(double,5)


MACRO_INSTANTIATE_STRIO_VECT_TYPE(cPt2di)


void OneBenchStrIO(std::string aStr,const  std::vector<std::string> & aV)
{
   // std::string aStr =
   std::vector<std::string> aV2 =  cStrIO<std::vector<std::string> >::FromStr(aStr);
   if(aV!=aV2)
   {
      StdOut() << "STR=" << aStr << std::endl;
      StdOut() << "VEC=[";
      for (int aK=0 ; aK<int(aV2.size()) ; aK++)
      {
         if (aK!=0) StdOut() << ",";
         StdOut() << "{" << aV2[aK] << "}";
      }
      StdOut() << "]" << std::endl;
      MMVII_INTERNAL_ASSERT_bench((aV==aV2),"OneBenchStrIO");
   }
}

void BenchStrIO(cParamExeBench & aParam)
{
   if (! aParam.NewBench("StrIO")) return;
   OneBenchStrIO("[1,[2],3]",{"1","[2]","3"});
   OneBenchStrIO("[1,[2,4],3]",{"1","[2,4]","3"});
   OneBenchStrIO("[1,[2,4],[]]",{"1","[2,4]","[]"});

   OneBenchStrIO("[[[1]],[[2],4],[]]",{"[[1]]","[[2],4]","[]"});

   OneBenchStrIO("[1,2,3]",{"1","2","3"});
   OneBenchStrIO("[1]",{"1"});
   OneBenchStrIO("[]",{});
   OneBenchStrIO("[,1]",{"","1"});
   OneBenchStrIO("[,,,1]",{"","","","1"});
   OneBenchStrIO("[,]",{""});
   OneBenchStrIO("[1,2,]",{"1","2"});
   OneBenchStrIO("[1,2,,]",{"1","2",""});
   OneBenchStrIO("[1,2,,,,]",{"1","2","","",""});
   // OneBenchStrIO("[,,1,,3,]",{"","","1","","3",""});
   // Check that we get an error catched
   //    OneBenchStrIO("[",{});
   //    OneBenchStrIO("[1,2",{});
   // getchar();
   aParam.EndBench();
}

/* ==================================== */
/*                                      */
/*          Enumerated type             */
/*    eOpAff,                           */
/*                                      */
/* ==================================== */

MACRO_INSTANTIATE_STRIO_ENUM(eModeImaDepth,"ModeImaDepth")

MACRO_INSTANTIATE_STRIO_ENUM(eApF,"ApF")
MACRO_INSTANTIATE_STRIO_ENUM(eApDT,"ApDT")
MACRO_INSTANTIATE_STRIO_ENUM(eTyNums,"TypeNum")
MACRO_INSTANTIATE_STRIO_ENUM(eTyUEr,"TyUEr")
MACRO_INSTANTIATE_STRIO_ENUM(eTyInvRad,"TyInvRad")
MACRO_INSTANTIATE_STRIO_ENUM(eTyPyrTieP,"TyPyrTieP")
MACRO_INSTANTIATE_STRIO_ENUM(eProjPC,"ProjPC")
MACRO_INSTANTIATE_STRIO_ENUM(eSysCo,"SysCo")
MACRO_INSTANTIATE_STRIO_ENUM(eTopoObsSetType,"TopoObsSetType")
MACRO_INSTANTIATE_STRIO_ENUM(eTopoObsType,"TopoObsType")
MACRO_INSTANTIATE_STRIO_ENUM(eTopoStOriStat,"TopoStOriStat")
MACRO_INSTANTIATE_STRIO_ENUM(eOpAff,"OpAff")
MACRO_INSTANTIATE_STRIO_ENUM(eModeEpipMatch,"ModeEpiMatch")
MACRO_INSTANTIATE_STRIO_ENUM(eModeGeom,"ModeGeom")
MACRO_INSTANTIATE_STRIO_ENUM(eModePaddingEpip,"ModePadEpip")
MACRO_INSTANTIATE_STRIO_ENUM(eModeSignSIFT,"ModeSignSIFT")
MACRO_INSTANTIATE_STRIO_ENUM(eTypeMap2D,"TypeMap2D")
MACRO_INSTANTIATE_STRIO_ENUM(eModeCaracMatch,"ModeCaracMatch")
MACRO_INSTANTIATE_STRIO_ENUM(eDCTFilters,"DCTFilters")
MACRO_INSTANTIATE_STRIO_ENUM(eTyCodeTarget,"TypeCodedTarget")
MACRO_INSTANTIATE_STRIO_ENUM(eModResBund,"ModeResidualBundle")
MACRO_INSTANTIATE_STRIO_ENUM(eModeTestPropCov,"TestPropCov")
MACRO_INSTANTIATE_STRIO_ENUM(eMTDIm,"TypeMTDIm")
MACRO_INSTANTIATE_STRIO_ENUM(eFormatExtern,"ExternalFormat")
MACRO_INSTANTIATE_STRIO_ENUM(eTypeSerial,"TypeSerial")
MACRO_INSTANTIATE_STRIO_ENUM(eTAAr,"TypeAAr")
MACRO_INSTANTIATE_STRIO_ENUM(eTA2007,"TA2007")
MACRO_INSTANTIATE_STRIO_ENUM(eTySC,"TySC")
MACRO_INSTANTIATE_STRIO_ENUM(eTyUnitAngle,"AngleUnit")
MACRO_INSTANTIATE_STRIO_ENUM(eModeFusionData,"ModeFusionData")
MACRO_INSTANTIATE_STRIO_ENUM(eTyClino,"TypeClino")
MACRO_INSTANTIATE_STRIO_ENUM(eTypeDBCam,"TypeCamDataBase")
MACRO_INSTANTIATE_STRIO_ENUM(eTyInstr,"TypeInstr")

MACRO_INSTANTIATE_STRIO_ENUM(eTypeSensor,"TypeSensor")
MACRO_INSTANTIATE_STRIO_ENUM(eFormatSensor,"FormatSensor")
MACRO_INSTANTIATE_STRIO_ENUM(eModeSSR,"ModeSRR")
MACRO_INSTANTIATE_STRIO_ENUM(eImatchCrit,"ImatchCrit")
MACRO_INSTANTIATE_STRIO_ENUM(eTargetDistanceEstim,"TargetDistanceEstim")
MACRO_INSTANTIATE_STRIO_ENUM(eModeWeighter,"ModeWeighter")
MACRO_INSTANTIATE_STRIO_ENUM(eDistrVirTPs,"DistrVirTPs")
MACRO_INSTANTIATE_STRIO_ENUM(eTriCandPool,"TriCandPool")

MACRO_INSTANTIATE_STRIO_ENUM(eStepOriRelPipeline,"StepOriRelPipeline")

};
