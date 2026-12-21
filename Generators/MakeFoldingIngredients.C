#include "TTree.h"
#include "TLeafF16.h"
#pragma link C++ class TLeafF16+;
#include "Funcs.h"
#include "BranchList.h"
#include "Systematics.h"
#include "EnergyEstimatorFuncs.h"
#include "BinningFuncs.h"
#include "PlotFuncs.h"
#include "MultiChannelHistograms.h"

using namespace syst;
using namespace binning;

// Convert everything to "cross section space", restore binnings
// and generate covariance matrices needed for studies on different
// data release recipes

// mode: proton multiplicity split, Inclusive, TrueNP or TrueRecoNP (see Funcs.h),
// empty uses $DIS_NP_MODE or Inclusive. Selects the channels and the Analysis directory.
// When split by reco protons, FFGenerators.root keeps all of the reco channels together in
// the numeric binning scheme used by Histograms.root, so the covariances include the 
// correlations between channels.
void MakeFoldingIngredients(std::string var_list="",std::string mode=""){

  if(mode != "") SetNPMode(mode);
  std::cout << "MakeFoldingIngredients: mode " << NPMode() << ", writing to " << AnalysisDir() << std::endl;

  bool load_asimov = true;
  std::vector<std::string> vars = var_names;
  // Override the variable list from the command line, e.g. root 'Macro.C("MuonMom,W")'
  if(var_list != "") vars = SplitString(var_list);
  std::vector<std::string> generators = {"Untunedv3.0.6","v3.0.6","NuWro","GiBUU"};

  bool blinded = true;
  bool add_detvars = true;
  bool alt_method = false;

  for(const std::string& var : vars){
    std::cout << var << std::endl;

    // Skip variables whose histograms / generator predictions haven't been generated
    const std::string rootfiles = AnalysisDir()+"/"+var+"/rootfiles/";
    std::vector<std::string> required = {rootfiles+"Histograms.root",rootfiles+"GeneratorXSec.root"};
    if(add_detvars) required.push_back(rootfiles+"Detvars.root");
    if(!FilesExist(required,var)) continue;

    hist::MultiChannelHistogramManager mchm(var,true);
    mchm.SetTrueChannelList(TrueChannels());
    mchm.SetRecoChannelList(RecoChannels());
    mchm.LoadTemplates();    

    std::vector<TH1D*> h_v;
    std::vector<std::string> legs;
    std::vector<int> cols;
    std::vector<std::string> chi2s;

    // Open the file containing the histograms
    TFile* f_hist = TFile::Open((AnalysisDir()+"/"+var+"/rootfiles/Histograms.root").c_str());
    const double POT = ((TH1D*)f_hist->Get("Meta/POT"))->GetBinContent(1);

    // If requested, get the detvars as well
    TFile* f_detvar = add_detvars ? TFile::Open((AnalysisDir()+"/"+var+"/rootfiles/Detvars.root").c_str()) : nullptr;

    // Open the file containing the generator predictions
    TFile* f_gen = TFile::Open((AnalysisDir()+"/"+var+"/rootfiles/GeneratorXSec.root").c_str());

    // Open a file to write the outputs
    TFile* f_out = new TFile((AnalysisDir()+"/"+var+"/rootfiles/FFGenerators.root").c_str(),"RECREATE");

    // Open the file containing the flux variations
    TFile* f_flux_ratios = TFile::Open("../Flux/FluxRatios.root");
    //const TH2D* h_gen_truth_2d = (TH2D*)f_gen->Get(("h_xsec_2D_"+var+"_"+gen).c_str());
    const TH1D* h_numu_integrals = (TH1D*)f_flux_ratios->Get("IntegralRatios/h_NuMu_IntegralRatio");
    const TH1D* h_numubar_integrals = (TH1D*)f_flux_ratios->Get("IntegralRatios/h_NuMuBar_IntegralRatio");

    // Fold the generators through the CV response and write
    f_out->mkdir("CV");
    f_out->cd("CV");

    TH2D* h_res_cv = (TH2D*)f_hist->Get("Response/CV/h_Signal");
    std::vector<TH1D*> h_gen_ff_cv_v;
    for(std::string gen : generators){
      TH1D* h_truth = (TH1D*)f_gen->Get(("h_xsec_"+var+"_"+gen).c_str());
      mchm.RestoreUnlessSplit(h_truth,true);
      h_truth->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
      h_truth->Write((gen+"_Truth").c_str());
      h_gen_ff_cv_v.push_back(Multiply(h_truth,h_res_cv,"h_xsec_ff_"+gen)); 
      mchm.RestoreUnlessSplit(h_gen_ff_cv_v.back());
      h_gen_ff_cv_v.back()->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
      h_gen_ff_cv_v.back()->Write(gen.c_str()); 
    }

    // Also write the data and background
    TH1D* h_bg_cv = (TH1D*)f_hist->Get("Reco/CV/h_AllBG");
    CrossSectionH(h_bg_cv,POT);
    mchm.RestoreUnlessSplit(h_bg_cv);
    h_bg_cv->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
    h_bg_cv->Write("BG");

    TH1D* h_reco_data = blinded ? (TH1D*)f_hist->Get("Reco/CV/h_Tot")->Clone("h_reco_data") 
                                : (TH1D*)f_hist->Get("Reco/CV/h_Data")->Clone("h_reco_data");

    CrossSectionH(h_reco_data,POT);
    mchm.RestoreUnlessSplit(h_reco_data);
    h_reco_data->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
    h_reco_data->Write("Data");

    TH1D* h_bgs_data = (TH1D*)h_reco_data->Clone("BGSData");
    h_bgs_data->Add(h_bg_cv,-1);
    h_bgs_data->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
    h_bgs_data->Write("BGSData");

    f_out->cd();
  
    // Calculate and store the data stat and BG MC stat errors 
    f_out->mkdir("Cov");
    f_out->mkdir("Vars");

    f_out->mkdir("Cov/DataStat");
    f_out->cd("Cov/DataStat"); 
    
    TH2D* h_cov_data_stat = blinded ? (TH2D*)f_hist->Get("Reco/Cov/EstDataStat/Cov_Tot") 
                                    : (TH2D*)f_hist->Get("Reco/Cov/MCStat/Cov_Data");
    CrossSectionCov(h_cov_data_stat,POT);
    mchm.RestoreUnlessSplit(h_cov_data_stat); 
    h_cov_data_stat->Write("h_Cov");

    f_out->cd();
    f_out->mkdir("Cov/BGMCStat");
    f_out->cd("Cov/BGMCStat");    

    TH2D* h_cov_bg_mc_stat = (TH2D*)f_hist->Get("Reco/Cov/MCStat/Cov_AllBG");
    CrossSectionCov(h_cov_bg_mc_stat,POT);
    mchm.RestoreUnlessSplit(h_cov_bg_mc_stat);
    h_cov_bg_mc_stat->Write("h_Cov");

    f_out->cd();

    // Calculate background predictions and various non-generator specific objects 

    std::map<std::string,std::vector<TH1D*>> h_bg_m;

    for(int i_s=0;i_s<kSystMAX;i_s++){
      std::string sys = sys_str.at(i_s);
      f_out->cd();
      f_out->mkdir(("Vars/"+sys+"/BG").c_str());
      f_out->cd(("Vars/"+sys+"/BG").c_str());
      std::vector<TH1D*> h_bg_v; 
      for(int i_u=0;i_u<sys_nuniv.at(i_s);i_u++){
        h_bg_v.push_back((TH1D*)f_hist->Get(("Reco/Vars/"+sys+"/h_AllBG_"+std::to_string(i_u)).c_str()));
        CrossSectionH(h_bg_v.back(),POT);
        mchm.RestoreUnlessSplit(h_bg_v.back());
        h_bg_v.back()->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
        h_bg_v.back()->Write(("BG_"+std::to_string(i_u)).c_str());
      }
      h_bg_m[sys] = h_bg_v;

      f_out->cd();
      f_out->mkdir(("Cov/"+sys+"/BG").c_str());
      f_out->cd(("Cov/"+sys+"/BG").c_str());
      TH2D *c,*fc;
      CalcCovMultisim(sys,h_bg_v,c,fc);
      mchm.RestoreUnlessSplit(c);
      c->Write("Cov_BG");

      if(i_s != kFlux){
        f_out->cd();
        f_out->mkdir(("Vars/"+sys+"/Data").c_str());
        f_out->cd(("Vars/"+sys+"/Data").c_str());
        for(int i_u=0;i_u<sys_nuniv.at(i_s);i_u++){
          h_reco_data->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
          h_reco_data->Write(("Data_"+std::to_string(i_u)).c_str());
        }
        f_out->cd();
        f_out->mkdir(("Cov/"+sys+"/Data").c_str());
        f_out->cd(("Cov/"+sys+"/Data").c_str());
        TH2D* h_cov_data_tmp = (TH2D*)c->Clone("Cov_Data");
        h_cov_data_tmp->Reset();
        h_cov_data_tmp->Write("Cov_Data");

        f_out->cd();
        f_out->mkdir(("Vars/"+sys+"/BGSData").c_str());
        f_out->cd(("Vars/"+sys+"/BGSData").c_str());
        for(int i_u=0;i_u<sys_nuniv.at(i_s);i_u++){
          TH1D* h_bgs_data_tmp = (TH1D*)h_reco_data->Clone(("BGSData_"+std::to_string(i_u)).c_str());
          h_bgs_data_tmp->Add(h_bg_v.at(i_u),-1);
          h_bgs_data_tmp->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
          h_bgs_data_tmp->Write(("BGSData_"+std::to_string(i_u)).c_str());   
        }

        f_out->cd();
        f_out->mkdir(("Cov/"+sys+"/BGSData").c_str());
        f_out->cd(("Cov/"+sys+"/BGSData").c_str());
        TH2D* h_cov_bgs_data_tmp = (TH2D*)c->Clone("Cov_BGSData");
        h_cov_bgs_data_tmp->Write("Cov_BGSData");
      }

    }


    for(int i_s=0;i_s<kUnisimMAX;i_s++){
      std::string sys = unisims_str.at(i_s);
      f_out->cd();
      f_out->mkdir(("Vars/"+sys+"/BG").c_str());
      f_out->cd(("Vars/"+sys+"/BG").c_str());
      TH1D* h = (TH1D*)f_hist->Get(("Reco/Vars/"+sys+"/h_AllBG").c_str());
      CrossSectionH(h,POT);
      mchm.RestoreUnlessSplit(h);
      h->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
      h->Write("BG");

      f_out->cd();
      f_out->mkdir(("Cov/"+sys+"/BG").c_str());
      f_out->cd(("Cov/"+sys+"/BG").c_str());
      TH2D *c,*fc;
      CalcCovUnisim(sys,h_bg_cv,h,c,fc);
      mchm.RestoreUnlessSplit(c);
      c->Write("Cov_BG");

      f_out->cd();
      f_out->mkdir(("Vars/"+sys+"/Data").c_str());
      f_out->cd(("Vars/"+sys+"/Data").c_str());
      h_reco_data->Write("Data");

      f_out->cd();
      f_out->mkdir(("Cov/"+sys+"/Data").c_str());
      f_out->cd(("Cov/"+sys+"/Data").c_str());
      TH2D* h_cov_data_tmp = (TH2D*)c->Clone("Cov_Data");
      h_cov_data_tmp->Reset();
      h_cov_data_tmp->Write("Cov_Data");

      f_out->cd();
      f_out->mkdir(("Vars/"+sys+"/BGSData").c_str());
      f_out->cd(("Vars/"+sys+"/BGSData").c_str());
      TH1D* h_bgs_data_tmp = (TH1D*)h_reco_data->Clone("BGSData");
      h_bgs_data_tmp->Add(h,-1);
      h_bgs_data_tmp->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
      h_bgs_data_tmp->Write("BGSData");   
      
      f_out->cd();
      f_out->mkdir(("Cov/"+sys+"/BGSData").c_str());
      f_out->cd(("Cov/"+sys+"/BGSData").c_str());
      TH2D* h_cov_bgs_data_tmp = (TH2D*)c->Clone("Cov_BGSData");
      h_cov_bgs_data_tmp->Write("Cov_BGSData");

    }

    if(add_detvars){
 
      TH1D* h_detvar_bg_cv = (TH1D*)f_detvar->Get("Reco/CV/h_AllBG");
      mchm.RestoreUnlessSplit(h_detvar_bg_cv);

      // Ratio to rescale detvars as they're not scaled to same POT
      // This is the scale (including division by flux and targets) to 
      // give the detvars the same normalisation as the CV
      // Note that we still need to compare with the detvar CV to get any uncertainties
      double scale = IntegralWithOU(h_bg_cv)/IntegralWithOU(h_detvar_bg_cv); 
      h_detvar_bg_cv->Scale(scale);

      f_out->cd();
      f_out->mkdir("Vars/DetvarCV/BG");
      f_out->cd("Vars/DetvarCV/BG");
      h_detvar_bg_cv->SetTitle("d#sigma (10^{-38} cm^{2})");
      h_detvar_bg_cv->Write("BG");

      f_out->cd();
      f_out->mkdir("Vars/DetvarCV/Data");
      f_out->cd("Vars/DetvarCV/Data");
      TH1D* h_data_tmp = (TH1D*)h_reco_data->Clone("Data");
      h_data_tmp->SetTitle("d#sigma (10^{-38} cm^{2})");
      h_data_tmp->Write("Data");

      f_out->cd();
      f_out->mkdir("Vars/DetvarCV/BGSData");
      f_out->cd("Vars/DetvarCV/BGSData");
      TH1D* h_bgs_data_tmp = (TH1D*)h_reco_data->Clone("BGSData");
      h_bgs_data_tmp->Add(h_detvar_bg_cv,-1);
      h_bgs_data_tmp->SetTitle("d#sigma (10^{-38} cm^{2})");
      h_bgs_data_tmp->Write("BGSData");

      for(int i_s=0;i_s<kDetvarMAX;i_s++){
        std::string sys = detvar_str.at(i_s);
        std::cout << sys << std::endl;
        f_out->cd();
        f_out->mkdir(("Vars/"+sys+"/BG").c_str());
        f_out->cd(("Vars/"+sys+"/BG").c_str());
        TH1D* h = (TH1D*)f_detvar->Get(("Reco/Vars/"+sys+"/h_AllBG").c_str());
        mchm.RestoreUnlessSplit(h);
        h->Scale(scale);

        h->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
        h->Write("BG");

        f_out->cd();
        f_out->mkdir(("Cov/"+sys+"/BG").c_str());
        f_out->cd(("Cov/"+sys+"/BG").c_str());
        TH2D *c,*fc;
        CalcCovUnisim(sys,h_detvar_bg_cv,h,c,fc);
        mchm.RestoreUnlessSplit(c);
        c->Write("Cov_BG");

        f_out->cd();
        f_out->mkdir(("Vars/"+sys+"/Data").c_str());
        f_out->cd(("Vars/"+sys+"/Data").c_str());
        h_reco_data->Write("Data");

        f_out->cd();
        f_out->mkdir(("Cov/"+sys+"/Data").c_str());
        f_out->cd(("Cov/"+sys+"/Data").c_str());
        TH2D* h_cov_data_tmp = (TH2D*)c->Clone("Cov_Data");
        h_cov_data_tmp->Reset();
        h_cov_data_tmp->Write("Cov_Data");

        f_out->cd();
        f_out->mkdir(("Vars/"+sys+"/BGSData").c_str());
        f_out->cd(("Vars/"+sys+"/BGSData").c_str());
        TH1D* h_bgs_data_tmp2 = (TH1D*)h_reco_data->Clone("BGSData");
        h_bgs_data_tmp2->Add(h,-1);
        h_bgs_data_tmp2->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
        h_bgs_data_tmp2->Write("BGSData");   
        
        f_out->cd();
        f_out->mkdir(("Cov/"+sys+"/BGSData").c_str());
        f_out->cd(("Cov/"+sys+"/BGSData").c_str());
        TH2D* h_cov_bgs_data_tmp = (TH2D*)c->Clone("Cov_BGSData");
        h_cov_bgs_data_tmp->Write("Cov_BGSData");

      }

    }

    // Calculate the data and BG subtracted data when using different total fluxes
    f_out->cd();
    f_out->mkdir("Vars/Flux/Data");
    f_out->cd("Vars/Flux/Data");
    std::vector<TH1D*> h_data_v; 
    for(int i_u=0;i_u<sys_nuniv.at(kFlux);i_u++){

      double ratio = (h_numu_integrals->GetBinContent(i_u+1)*flux_numu + h_numubar_integrals->GetBinContent(i_u+1)*flux_numubar)/(flux_numu+flux_numubar);

      h_data_v.push_back(blinded ? (TH1D*)f_hist->Get("Reco/CV/h_Tot")->Clone(("h_reco_data_"+std::to_string(i_u)).c_str())
                                 : (TH1D*)f_hist->Get("Reco/CV/h_Data")->Clone(("h_reco_data_"+std::to_string(i_u)).c_str()));

      if(!alt_method) CrossSectionH(h_data_v.back(),POT*ratio);
      else CrossSectionH(h_data_v.back(),POT);
      mchm.RestoreUnlessSplit(h_data_v.back());
      h_data_v.back()->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
      h_data_v.back()->Write(("Data_"+std::to_string(i_u)).c_str());
    }

    f_out->cd();
    f_out->mkdir("Cov/Flux/Data");
    f_out->cd("Cov/Flux/Data");
    TH2D *c,*fc;
    CalcCovMultisim("Flux",h_data_v,c,fc);
    mchm.RestoreUnlessSplit(c);
    c->Write("Cov_Data");

    f_out->cd();
    f_out->mkdir("Vars/Flux/BGSData");
    f_out->cd("Vars/Flux/BGSData");
    std::vector<TH1D*> h_bgs_data_v; 
    for(int i_u=0;i_u<sys_nuniv.at(kFlux);i_u++){

      double ratio = (h_numu_integrals->GetBinContent(i_u+1)*flux_numu + h_numubar_integrals->GetBinContent(i_u+1)*flux_numubar)/(flux_numu+flux_numubar);

      h_bgs_data_v.push_back(blinded ? (TH1D*)f_hist->Get("Reco/CV/h_Tot")->Clone(("h_bgs_data_"+std::to_string(i_u)).c_str())
                                     : (TH1D*)f_hist->Get("Reco/CV/h_Data")->Clone(("h_bgs_data_"+std::to_string(i_u)).c_str()));

      TH1D* h_bg = (TH1D*)f_hist->Get(("Reco/Vars/Flux/h_AllBG_"+std::to_string(i_u)).c_str());
      h_bgs_data_v.back()->Add(h_bg,-1);
      if(!alt_method) CrossSectionH(h_bgs_data_v.back(),POT*ratio);
      else CrossSectionH(h_bgs_data_v.back(),POT);

      mchm.RestoreUnlessSplit(h_bgs_data_v.back());
      h_bgs_data_v.back()->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
      h_bgs_data_v.back()->Write(("BGSData_"+std::to_string(i_u)).c_str());
    }

    f_out->cd();
    f_out->mkdir("Cov/Flux/BGSData");
    f_out->cd("Cov/Flux/BGSData");
    TH2D *c_flux,*fc_flux;
    CalcCovMultisim("Flux",h_bgs_data_v,c_flux,fc_flux);
    mchm.RestoreUnlessSplit(c_flux);
    c_flux->Write("Cov_BGSData");


    // Fold the generator predictions in different universes
    for(size_t i_g=0;i_g<generators.size();i_g++){

      std::string gen = generators.at(i_g);
      std::cout << gen << std::endl;

      const TH1D* h_gen_truth = (TH1D*)f_gen->Get(("h_xsec_"+var+"_"+gen).c_str());

      // Multisims
      for(int i_s=0;i_s<kSystMAX;i_s++){
        if(i_s == kFlux) continue;
        std::string sys = sys_str.at(i_s);
        f_out->cd();
        f_out->mkdir(("Vars/"+sys+"/"+gen).c_str());
        f_out->cd(("Vars/"+sys+"/"+gen).c_str());
        std::vector<TH1D*> h;
        for(int i_u=0;i_u<sys_nuniv.at(i_s);i_u++){
          TH2D* h_res = (TH2D*)f_hist->Get(("Response/Vars/"+sys+"/h_Signal_"+std::to_string(i_u)).c_str());
          h.push_back(Multiply(h_gen_truth,h_res,"Pred_"+std::to_string(i_u)));
          mchm.RestoreUnlessSplit(h.back());
          h.back()->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
          h.back()->Write(("Pred_"+std::to_string(i_u)).c_str());
        }
        f_out->cd();
        f_out->mkdir(("Cov/"+sys+"/"+gen).c_str());
        f_out->cd(("Cov/"+sys+"/"+gen).c_str());
        TH2D *c,*fc;
        CalcCovMultisim(sys,h,c,fc);
        mchm.RestoreUnlessSplit(c);
        c->Write("Cov_Pred");
      }

      // Unisims
      for(int i_s=0;i_s<kUnisimMAX;i_s++){
        std::string sys = unisims_str.at(i_s);
        f_out->cd();
        f_out->mkdir(("Vars/"+sys+"/"+gen).c_str());
        f_out->cd(("Vars/"+sys+"/"+gen).c_str());
        TH1D* h = Multiply(h_gen_truth,(TH2D*)f_hist->Get(("Response/Vars/"+sys+"/h_Signal").c_str()),"Pred");
        mchm.RestoreUnlessSplit(h);
        h->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
        h->Write("Pred");

        f_out->cd();
        f_out->mkdir(("Cov/"+sys+"/"+gen).c_str());
        f_out->cd(("Cov/"+sys+"/"+gen).c_str());
        TH2D *c,*fc;
        CalcCovUnisim(sys,h_gen_ff_cv_v.at(i_g),h,c,fc);
        mchm.RestoreUnlessSplit(c);
        c->Write("Cov_Pred");
      }

      if(add_detvars){

        f_out->cd();
        f_out->mkdir(("Vars/DetvarCV/"+gen).c_str());
        f_out->cd(("Vars/DetvarCV/"+gen).c_str());
        TH1D* h = Multiply(h_gen_truth,(TH2D*)f_detvar->Get("Response/CV/h_Signal"),"Pred");
        mchm.RestoreUnlessSplit(h);
        h->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
        h->Write("Pred");

        for(int i_s=0;i_s<kDetvarMAX;i_s++){

          std::string sys = detvar_str.at(i_s);
          f_out->cd();
          f_out->mkdir(("Vars/"+sys+"/"+gen).c_str());
          f_out->cd(("Vars/"+sys+"/"+gen).c_str());
          TH1D* h = Multiply(h_gen_truth,(TH2D*)f_detvar->Get(("Response/Vars/"+sys+"/h_Signal").c_str()),"Pred");
          mchm.RestoreUnlessSplit(h);
          h->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
          h->Write("Pred");

          f_out->cd();
          f_out->mkdir(("Cov/"+sys+"/"+gen).c_str());
          f_out->cd(("Cov/"+sys+"/"+gen).c_str());
          TH2D *c,*fc;
          CalcCovUnisim(sys,h_gen_ff_cv_v.at(i_g),h,c,fc);
          mchm.RestoreUnlessSplit(c);
          c->Write("Cov_Pred");

        }
          
      }





      // Calculate the generator predictions in each flux universe
      const TH2D* h_gen_truth_2d = (TH2D*)f_gen->Get(("h_xsec_2D_"+var+"_"+gen).c_str());
      f_out->cd();
      f_out->mkdir(("Vars/Flux/"+gen).c_str());
      f_out->cd(("Vars/Flux/"+gen).c_str());
      std::vector<TH1D*> h_gen_ff_flux_v;
      for(int i_u=0;i_u<sys_nuniv.at(kFlux);i_u++){
        TH1D* h_flux_ratio = !alt_method ? (TH1D*)f_flux_ratios->Get(Form("ShapeRatios/NuMu/h_NuMu_ShapeRatio_%i",i_u)) // Ratio of alt flux to CV in true nu_e
                                         : (TH1D*)f_flux_ratios->Get(Form("Ratios/NuMu/h_NuMu_FluxRatio_%i",i_u));
        
        TH1D* h_gen_truth_flux = Multiply(h_flux_ratio,h_gen_truth_2d,Form("h_gen_truth_f%i",i_u)); // Gen truth in flux universe
        h_gen_truth_flux->GetXaxis()->SetTitle(h_gen_truth_2d->GetYaxis()->GetTitle());
        h_gen_truth_flux->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
        h_gen_truth_flux->Write(("Truth_"+std::to_string(i_u)).c_str());
        TH2D* h_res = (TH2D*)f_hist->Get(("Response/Vars/Flux/h_Signal_"+std::to_string(i_u)).c_str());
        h_gen_ff_flux_v.push_back(Multiply(h_gen_truth_flux,h_res,Form("h_gen_f%i",i_u))); // Gen in reco space in flux universe
        delete h_gen_truth_flux;
        mchm.RestoreUnlessSplit(h_gen_ff_flux_v.back());
        h_gen_ff_flux_v.back()->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
        h_gen_ff_flux_v.back()->Write(("Pred_"+std::to_string(i_u)).c_str());
      }

      f_out->cd();
      f_out->mkdir(("Cov/Flux/"+gen).c_str());
      f_out->cd(("Cov/Flux/"+gen).c_str());
      TH2D *c,*fc;
      CalcCovMultisim("Flux",h_gen_ff_flux_v,c,fc);
      c->Write("Cov_Pred");

    }

    f_hist->Close();
    f_gen->Close();
    f_out->Close();

    std::cout << "Finished cleaning up" << std::endl;
  }

}
