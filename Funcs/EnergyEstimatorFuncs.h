#ifndef _EnergyEstimatorFuncs_h_
#define _EnergyEstimatorFuncs_h_

#include "Funcs.h"

namespace ee {

enum estimators { kMuonKin , kMuonKinWNP , kPeLEELike0Pi , kTotalEDep , kSFMethod , kMAX };
const std::vector<std::string> estimators_str = { "MuonKin" , "MuonKinWNP" , "PeLEELike0Pi"  , "TotalEDep" , "SFMethod" };
const std::vector<std::string> estimators_leg = { "CCQE-like" , "W^{2}" , "Proton-Based"  , "Calorimetric" , "SF" };
const std::vector<int> colors = {kCyan+2,kBlue,kRed,kMagenta,kGreen+1};

double T2KEnergy(const TLorentzVector plepton){
  return (Mp*Mp - (Mn - Eb)*(Mn - Eb) - plepton.M()*plepton.M() + 2*(Mn - Eb)*plepton.E())/(2*(Mn - Eb - plepton.E() + plepton.P()*plepton.Vect().CosTheta()));
}

double T2KEnergyW(const TLorentzVector plepton,const double& W){
  return (W*W - (Mn - Eb)*(Mn - Eb) - plepton.M()*plepton.M() + 2*(Mn - Eb)*plepton.E())/(2*(Mn - Eb - plepton.E() + plepton.P()*plepton.Vect().CosTheta()));
}

double ubooneEnergy(const TLorentzVector plepton,const double& W,const int& nprot){
  return (W*W - nprot*nprot*(Mn - Eb)*(Mn - Eb) - plepton.M()*plepton.M() + nprot*2*(Mn - Eb)*plepton.E())/(2*(nprot*Mn - nprot*Eb - plepton.E() + plepton.P()*plepton.Vect().CosTheta()));
}

double peleeEnergy(const TLorentzVector plepton,const TLorentzVector pproton,const int nprot){
  return plepton.E() + pproton.E() - Eb*nprot - Mp*nprot;
}

double totaledepEnergy(const TLorentzVector plepton,const TLorentzVector pproton,const int nprot,const TLorentzVector ppi,const TLorentzVector ppi0){
  return plepton.E() + pproton.E() - Eb*nprot - Mp*nprot + ppi.E() + ppi0.E();
}

// Intermediate quantities used by the SF method, pz is the proton z momentum
void sfmethodVars(const TLorentzVector plepton,const TLorentzVector pproton,double& pt2,double& pL,double& pz){
  const TVector3& prot = pproton.Vect();
  const double Ep = pproton.E(); 
  pt2 = (prot + plepton.Vect()).Perp2();
  pL = (pow((MA + plepton.Pz() + prot.Z() - plepton.E() - Ep),2) - pt2 - MA1*MA1)/2/(MA + plepton.Pz() + prot.Z() - plepton.E() - Ep); 
  pz = prot.Z();
}

double sfmethodEnergy(const TLorentzVector plepton,const TLorentzVector pproton){
  double pt2,pL,pz;
  sfmethodVars(plepton,pproton,pt2,pL,pz);
  return plepton.Pz() + pz - pL;

}

double GetEnergy(const TLorentzVector plepton,const double& W,const TLorentzVector pprotons,const int& nprot,const TLorentzVector ppions, const int& npi,const TLorentzVector ppi0s,int npi0,int est){
  if(est < 0 || est >= kMAX) throw std::invalid_argument("GetEnergy: invalid estimator");

  switch(est){
    case kMuonKin: return T2KEnergy(plepton);
    case kMuonKinWNP: if(nprot > 0) return ubooneEnergy(plepton,W,nprot); else return -1;
    case kPeLEELike0Pi: if(npi == 0 && npi0 == 0) return peleeEnergy(plepton,pprotons,nprot); else return -1;
    case kTotalEDep: return totaledepEnergy(plepton,pprotons,nprot,ppions,ppi0s);
    case kSFMethod: if(nprot == 1 && npi == 0 && npi0 == 0) return sfmethodEnergy(plepton,pprotons); else return -1;
    default: return -1;
  }

  return -1;

}

std::vector<double> GetEnergyEst(const TLorentzVector plepton,const double& W,const TLorentzVector pprotons,const int& nprot,const TLorentzVector ppions, const int& npi,const TLorentzVector ppi0s,int npi0){

  std::vector<double> e;

  for(int i_e=0;i_e<kMAX;i_e++)
    e.push_back(GetEnergy(plepton,W,pprotons,nprot,ppions,npi,ppi0s,npi0,i_e));

  return e;

}

///////////////////////////////////////////////////////////////////////
// Transverse (TKI) and generalised (GKI) kinematic imbalance for 1mu1p0pi events
//
// TKI (Lu et al., PRC 94 015503; PRC 99 055504), beam along z:
//   dpT = pT_mu + pT_p
//   DeltaPT     = |dpT|
//   DeltaAlphaT = angle between -pT_mu and dpT [deg]
//   DeltaPhiT   = angle between -pT_mu and pT_p [deg]
//   DeltaPTx    = (z x pT_mu^).dpT
//   DeltaPTy    = -pT_mu^.dpT
//   DeltaPL     = R/2 - (MA'^2 + dpT^2)/2R,  R = MA + pL_mu + pL_p - E_mu - E_p
//   Pn          = sqrt(dpT^2 + DeltaPL^2)
// with MA'= MA - Mn + tki_excitation, as in the MicroBooNE CC1p0pi TKI analysis
//
// GKI (MicroBooNE, PRD 109 092007), neutrino energy from calorimetry:
//   Ecal = E_mu + T_p + gki_binding,  q = (0,0,Ecal) - p_mu,  pn = p_p - q
//   GKIPn         = |pn|
//   GKIPnPar      = pn.q^
//   GKIPnPerp     = |pn - (pn.q^)q^|
//   GKIPnPerpX    = pn.(q^ x z^)/|q^ x z^|
//   GKIPnPerpY    = pn.((q^ x z^) x q^)/|(q^ x z^) x q^|
//   GKIAlpha3D    = angle between q and pn [deg]
//   GKIPhi3D      = angle between q and p_p [deg]

const double tki_excitation = 0.0309;
const double gki_binding = 0.04;

const std::vector<std::string> kinimb_vars = {
  "DeltaPT","DeltaAlphaT","DeltaPhiT","DeltaPTx","DeltaPTy","DeltaPL","Pn",
  "GKIPn","GKIPnPar","GKIPnPerp","GKIPnPerpX","GKIPnPerpY","GKIAlpha3D","GKIPhi3D"
};

// Add every kinematic imbalance variable to the map with the dummy value
void InitKinImbalanceVars(std::map<std::string,double>& vars){
  for(const std::string& v : kinimb_vars) vars[v] = -1000;
}

// Fill the kinematic imbalance variables from the muon and proton four momenta
void FillKinImbalanceVars(std::map<std::string,double>& vars,const TLorentzVector plepton,const TLorentzVector pproton){

  const double rad2deg = 180.0/TMath::Pi();
  const TVector3 z(0,0,1);

  // TKI
  const TVector3 pT_mu(plepton.Px(),plepton.Py(),0);
  const TVector3 pT_p(pproton.Px(),pproton.Py(),0);
  const TVector3 dpT = pT_mu + pT_p;
  vars.at("DeltaPT") = dpT.Mag();
  if(pT_mu.Mag() > 0 && dpT.Mag() > 0) vars.at("DeltaAlphaT") = rad2deg*(-pT_mu).Angle(dpT);
  if(pT_mu.Mag() > 0 && pT_p.Mag() > 0) vars.at("DeltaPhiT") = rad2deg*(-pT_mu).Angle(pT_p);
  if(pT_mu.Mag() > 0){
    const TVector3 u = pT_mu.Unit();
    vars.at("DeltaPTx") = z.Cross(u).Dot(dpT);
    vars.at("DeltaPTy") = -u.Dot(dpT);
  }
  const double MA_prime = MA - Mn + tki_excitation;
  const double R = MA + plepton.Pz() + pproton.Pz() - plepton.E() - pproton.E();
  if(R != 0){
    const double dpL = R/2 - (MA_prime*MA_prime + dpT.Mag2())/(2*R);
    vars.at("DeltaPL") = dpL;
    vars.at("Pn") = sqrt(dpT.Mag2() + dpL*dpL);
  }

  // GKI
  const double Ecal = plepton.E() + (pproton.E() - Mp) + gki_binding;
  const TVector3 q = Ecal*z - plepton.Vect();
  const TVector3 pn = pproton.Vect() - q;
  vars.at("GKIPn") = pn.Mag();
  if(q.Mag() > 0){
    const TVector3 qhat = q.Unit();
    const double pn_par = pn.Dot(qhat);
    vars.at("GKIPnPar") = pn_par;
    vars.at("GKIPnPerp") = (pn - pn_par*qhat).Mag();
    const TVector3 x = qhat.Cross(z);
    if(x.Mag() > 0){
      const TVector3 xhat = x.Unit();
      const TVector3 yhat = xhat.Cross(qhat).Unit();
      vars.at("GKIPnPerpX") = pn.Dot(xhat);
      vars.at("GKIPnPerpY") = pn.Dot(yhat);
    }
    if(pn.Mag() > 0) vars.at("GKIAlpha3D") = rad2deg*q.Angle(pn);
    if(pproton.Vect().Mag() > 0) vars.at("GKIPhi3D") = rad2deg*q.Angle(pproton.Vect());
  }

}

}

#endif
