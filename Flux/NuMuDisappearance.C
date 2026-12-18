#include "TTree.h"
#include "TLeafF16.h"
#pragma link C++ class TLeafF16+;
#include "Funcs.h"
#include "PD_Funcs.h"
#include "WC_Funcs.h"
#include "LT_Funcs.h"
#include "BranchList.h"
#include "Systematics.h"
#include "EnergyEstimatorFuncs.h"
#include "BinningFuncs.h"
#include "WeightFuncs.h"
#include "OscFuncs.h"

using namespace syst;
using namespace binning;

// Reweight the true neutrino energy distribution with the two flavour
// numu survival probability for a grid of oscillation parameters

void NuMuDisappearance(){

  const int nbins = 200;

  // Grid of oscillation parameters
  const std::vector<std::pair<double,double>> osc_points = osc::OscPoints(); // (deltam2,theta)
  const int npoints = osc_points.size();

  TH1D* h_NuMu_CV = new TH1D("h_NuMu_CV","#nu_{#mu} True Neutrino Energy [GeV];Events/GeV",nbins,0,3);
  TH1D* h_NuMuBar_CV = new TH1D("h_NuMuBar_CV","#bar{#nu}_{#mu} True Neutrino Energy [GeV];Events/GeV",nbins,0,3);

  std::vector<TH1D*> h_NuMu_Osc(npoints,nullptr);
  std::vector<TH1D*> h_NuMuBar_Osc(npoints,nullptr);
  for(int i_p=0;i_p<npoints;i_p++){
    std::string params = Form(" #Deltam^{2} = %.2f eV^{2}, sin^{2}2#theta = %.3f",osc_points.at(i_p).first,pow(sin(2*osc_points.at(i_p).second),2));
    h_NuMu_Osc.at(i_p) = new TH1D(("h_NuMu_Osc_"+std::to_string(i_p)).c_str(),("#nu_{#mu}"+params+";True Neutrino Energy [GeV];Events/GeV").c_str(),nbins,0,3);
    h_NuMuBar_Osc.at(i_p) = new TH1D(("h_NuMuBar_Osc_"+std::to_string(i_p)).c_str(),("#bar{#nu}_{#mu}"+params+";True Neutrino Energy [GeV];Events/GeV").c_str(),nbins,0,3);
  }

  std::string in_dir = "/exp/uboone/data/users/cthorpe/DIS/Lanpandircell/retupled/";
  std::vector<std::string> files_v = {
    "run4b/Filtered_Merged_checkout_MCC9.10_Run4b_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist.root"/*,
    "run4c/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist_4c.root",
    "run4d/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist_4d.root",
    "run5/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist_5.root",*/
  };

  for(int i_f=0;i_f<files_v.size();i_f++){

    std::string file = in_dir + files_v.at(i_f);

    TFile* f_in = nullptr;
    TTree* t_in = nullptr;
    bool is_overlay,load_syst;
    LoadTreeFiltered(file,f_in,t_in,is_overlay,load_syst);

    for(int ievent=0;ievent<t_in->GetEntries();ievent++){

      //if(ievent > 10000) break;
      if (ievent % 5000 == 0) std::cout << "  " << ievent << " / " << t_in->GetEntries() << "\r" << std::flush;
      t_in->GetEntry(ievent);

      if(nu_pdg == 14) h_NuMu_CV->Fill(nu_e);
      if(nu_pdg == -14) h_NuMuBar_CV->Fill(nu_e);

      for(int i_p=0;i_p<npoints;i_p++){
        double w = osc::NuMuSurv(nu_e,osc_points.at(i_p).first,osc_points.at(i_p).second);
        if(nu_pdg == 14) h_NuMu_Osc.at(i_p)->Fill(nu_e,w);
        if(nu_pdg == -14) h_NuMuBar_Osc.at(i_p)->Fill(nu_e,w);
      }

    }

   f_in->Close();

  }

  // Integral ratios (one entry per oscillation point)
  TH1D* h_NuMu_IntegralRatio = new TH1D("h_NuMu_IntegralRatio","#nu_{#mu} Oscillated Integral Ratio;Oscillation Point;Integral / CV Integral",npoints,0,npoints);
  TH1D* h_NuMuBar_IntegralRatio = new TH1D("h_NuMuBar_IntegralRatio","#bar{#nu}_{#mu} Oscillated Integral Ratio;Oscillation Point;Integral / CV Integral",npoints,0,npoints);
  double cv_numu_integral = h_NuMu_CV->Integral();
  double cv_numubar_integral = h_NuMuBar_CV->Integral();
  for(int i_p=0;i_p<npoints;i_p++){
    h_NuMu_IntegralRatio->SetBinContent(i_p+1, h_NuMu_Osc.at(i_p)->Integral() / cv_numu_integral);
    h_NuMuBar_IntegralRatio->SetBinContent(i_p+1, h_NuMuBar_Osc.at(i_p)->Integral() / cv_numubar_integral);
  }

  // Ratio histograms (oscillated / CV)
  std::vector<TH1D*> h_NuMu_OscRatio(npoints,nullptr);
  std::vector<TH1D*> h_NuMuBar_OscRatio(npoints,nullptr);
  for(int i_p=0;i_p<npoints;i_p++){
    h_NuMu_OscRatio.at(i_p) = static_cast<TH1D*>(h_NuMu_Osc.at(i_p)->Clone(("h_NuMu_OscRatio_"+std::to_string(i_p)).c_str()));
    h_NuMu_OscRatio.at(i_p)->Divide(h_NuMu_CV);
    h_NuMuBar_OscRatio.at(i_p) = static_cast<TH1D*>(h_NuMuBar_Osc.at(i_p)->Clone(("h_NuMuBar_OscRatio_"+std::to_string(i_p)).c_str()));
    h_NuMuBar_OscRatio.at(i_p)->Divide(h_NuMuBar_CV);
  }

  // Ratio histograms (oscillated shape / CV shape)
  std::vector<TH1D*> h_NuMu_ShapeRatio(npoints,nullptr);
  std::vector<TH1D*> h_NuMuBar_ShapeRatio(npoints,nullptr);
  for(int i_p=0;i_p<npoints;i_p++){
    h_NuMu_ShapeRatio.at(i_p) = static_cast<TH1D*>(h_NuMu_Osc.at(i_p)->Clone(("h_NuMu_ShapeRatio_"+std::to_string(i_p)).c_str()));
    h_NuMu_ShapeRatio.at(i_p)->Scale(h_NuMu_CV->Integral()/h_NuMu_ShapeRatio.at(i_p)->Integral());
    h_NuMu_ShapeRatio.at(i_p)->Divide(h_NuMu_CV);
    h_NuMuBar_ShapeRatio.at(i_p) = static_cast<TH1D*>(h_NuMuBar_Osc.at(i_p)->Clone(("h_NuMuBar_ShapeRatio_"+std::to_string(i_p)).c_str()));
    h_NuMuBar_ShapeRatio.at(i_p)->Scale(h_NuMuBar_CV->Integral()/h_NuMuBar_ShapeRatio.at(i_p)->Integral());
    h_NuMuBar_ShapeRatio.at(i_p)->Divide(h_NuMuBar_CV);
  }

  // Set errors on all histograms to zero
  auto ZeroErrors = [](TH1D* h){ for(int i=0;i<h->GetNbinsX()+2;i++) h->SetBinError(i,0); };
  ZeroErrors(h_NuMu_CV);
  ZeroErrors(h_NuMuBar_CV);
  ZeroErrors(h_NuMu_IntegralRatio);
  ZeroErrors(h_NuMuBar_IntegralRatio);
  for(int i_p=0;i_p<npoints;i_p++){
    ZeroErrors(h_NuMu_Osc.at(i_p));
    ZeroErrors(h_NuMuBar_Osc.at(i_p));
    ZeroErrors(h_NuMu_OscRatio.at(i_p));
    ZeroErrors(h_NuMuBar_OscRatio.at(i_p));
    ZeroErrors(h_NuMu_ShapeRatio.at(i_p));
    ZeroErrors(h_NuMuBar_ShapeRatio.at(i_p));
  }

  // Table of the oscillation parameters used for each point
  TTree* t_points = new TTree("OscPoints","Oscillation parameters for each point");
  int point;
  double deltam2,sin22theta;
  t_points->Branch("point",&point);
  t_points->Branch("deltam2",&deltam2);
  t_points->Branch("sin22theta",&sin22theta);
  for(int i_p=0;i_p<npoints;i_p++){
    point = i_p;
    deltam2 = osc_points.at(i_p).first;
    sin22theta = pow(sin(2*osc_points.at(i_p).second),2);
    t_points->Fill();
  }

  TFile* f_out = new TFile("NuMuDisappearance.root","RECREATE");

  TDirectory* d_cv      = f_out->mkdir("CV");
  TDirectory* d_osc     = f_out->mkdir("Oscillated");
  TDirectory* d_osc_numu    = d_osc->mkdir("NuMu");
  TDirectory* d_osc_numubar = d_osc->mkdir("NuMuBar");

  TDirectory* d_ratio   = f_out->mkdir("Ratios");
  TDirectory* d_ratio_numu    = d_ratio->mkdir("NuMu");
  TDirectory* d_ratio_numubar = d_ratio->mkdir("NuMuBar");

  TDirectory* d_shaperatio   = f_out->mkdir("ShapeRatios");
  TDirectory* d_shaperatio_numu    = d_shaperatio->mkdir("NuMu");
  TDirectory* d_shaperatio_numubar = d_shaperatio->mkdir("NuMuBar");

  TDirectory* d_int     = f_out->mkdir("IntegralRatios");

  f_out->cd();
  t_points->Write();

  d_cv->cd();
  h_NuMu_CV->Write();
  h_NuMuBar_CV->Write();

  d_osc_numu->cd();
  for(int i_p=0;i_p<npoints;i_p++) h_NuMu_Osc.at(i_p)->Write();

  d_osc_numubar->cd();
  for(int i_p=0;i_p<npoints;i_p++) h_NuMuBar_Osc.at(i_p)->Write();

  d_ratio_numu->cd();
  for(int i_p=0;i_p<npoints;i_p++) h_NuMu_OscRatio.at(i_p)->Write();

  d_ratio_numubar->cd();
  for(int i_p=0;i_p<npoints;i_p++) h_NuMuBar_OscRatio.at(i_p)->Write();

  d_shaperatio_numu->cd();
  for(int i_p=0;i_p<npoints;i_p++) h_NuMu_ShapeRatio.at(i_p)->Write();

  d_shaperatio_numubar->cd();
  for(int i_p=0;i_p<npoints;i_p++) h_NuMuBar_ShapeRatio.at(i_p)->Write();

  d_int->cd();
  h_NuMu_IntegralRatio->Write();
  h_NuMuBar_IntegralRatio->Write();

  f_out->Close();

}
