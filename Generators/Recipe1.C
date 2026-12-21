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
#include "ChannelPlotFuncs.h"

using namespace syst;

// Calculate the forward folded cross sections and chi2s using the "right"
// method, use the full set of responses in calculating every systematic
// Combine the background predictions with the generators

// mode: proton multiplicity split, Inclusive, TrueNP or TrueRecoNP (see Funcs.h),
// empty uses $DIS_NP_MODE or Inclusive. Selects the channels and the Analysis directory.
// When split by reco protons the covariances cover all of the reco channels at once, so are
// drawn against reco bin number. The fractional errors are drawn separately for each channel.
void Recipe1(std::string var_list="",std::string mode=""){

  if(mode != "") SetNPMode(mode);
  std::cout << "Recipe1: mode " << NPMode() << ", writing to " << AnalysisDir() << std::endl;

  std::vector<std::string> vars = {"MuonMom"};
  //std::vector<std::string> vars = var_names;
  //vars.push_back("Enu");
  //vars.push_back("Norm");
  // Override the variable list from the command line, e.g. root 'Macro.C("MuonMom,W")'
  if(var_list != "") vars = SplitString(var_list);
  std::vector<std::string> generators = {"Untunedv3.0.6","v3.0.6","NuWro","GiBUU"};
  bool add_detvars = true;
  bool draw_o = false;
  bool draw_u = false;

  for(const std::string& var : vars){
    std::cout << var << std::endl;

    // Skip variables whose folding ingredients haven't been generated (run MakeFoldingIngredients.C)
    if(!FilesExist({AnalysisDir()+"/"+var+"/rootfiles/FFGenerators.root"},var)) continue;

    std::string plot_dir = AnalysisDir()+"/"+var+"/Plots/Recipe1/";
    gSystem->Exec(("mkdir -p " + plot_dir).c_str());

    // Binning templates, used to draw each reco channel
    hist::MultiChannelHistogramManager mchm(var,true);
    mchm.SetTrueChannelList(TrueChannels());
    mchm.SetRecoChannelList(RecoChannels());
    mchm.LoadTemplates();

    TFile* f_in = TFile::Open((AnalysisDir()+"/"+var+"/rootfiles/FFGenerators.root").c_str());
    TFile* f_out = new TFile((AnalysisDir()+"/"+var+"/rootfiles/Recipe1.root").c_str(),"RECREATE");

    TH2D* h_cov_data_stat = (TH2D*)f_in->Get("Cov/DataStat/h_Cov"); // Cov for errors on data 
    TH2D* h_cov_bg_mc_stat = (TH2D*)f_in->Get("Cov/BGMCStat/h_Cov");

    std::vector<TH2D*> h_cov_tot; // Total cov for each generator 
    std::map<std::string,std::vector<TH2D*>> h_cov_m; // map with cov by category for each generator

    for(std::string gen : generators){

      f_out->cd();
      f_out->mkdir(gen.c_str());
      f_out->cd(gen.c_str());

      TH1D* h_bgs_data = (TH1D*)f_in->Get("CV/BGSData");
      TH1D* h_pred = (TH1D*)f_in->Get(("CV/"+gen).c_str());

      // The covariance calculated in this macro only covers the Pred
      // side of the BGSData-Pred residual, so zero out BGSData's errors
      // rather than leave them showing an incomplete/misleading uncertainty
      for(int i=0;i<=h_bgs_data->GetNbinsX()+1;i++)
        h_bgs_data->SetBinError(i,0);
      h_bgs_data->Write("BGSData");

      h_cov_tot.push_back((TH2D*)f_in->Get("Cov/DataStat/h_Cov")->Clone(("h_Cov_Tot_"+gen).c_str()));
      h_cov_tot.back()->Reset();

      h_cov_m["DataStat"].push_back(h_cov_data_stat);
      h_cov_m["DataStat"].back()->Write("Cov_DataStat");
      h_cov_tot.back()->Add(h_cov_data_stat);

      h_cov_m["BGMCStat"].push_back(h_cov_bg_mc_stat);
      h_cov_m["BGMCStat"].back()->Write("Cov_BGMCStat");
      h_cov_tot.back()->Add(h_cov_bg_mc_stat);

      // Multisims
      for(int i_s=0;i_s<kSystMAX;i_s++){
        std::string sys = sys_str.at(i_s);
        std::vector<TH1D*> h;
        for(int i_u=0;i_u<sys_nuniv.at(i_s);i_u++){
          h.push_back((TH1D*)f_in->Get(("Vars/"+sys+"/BGSData/BGSData_"+std::to_string(i_u)).c_str())->Clone(("BGSData_c_"+std::to_string(i_u)).c_str()));
          h.back()->Add((TH1D*)f_in->Get(("Vars/"+sys+"/"+gen+"/Pred_"+std::to_string(i_u)).c_str()),-1);
        }
        TH2D *c,*fc;
        CalcCovMultisim(gen+"_"+sys,h,c,fc);
        h_cov_tot.back()->Add(c);
        h_cov_m[sys].push_back(c);
        h_cov_m[sys].back()->Write(("Cov_"+sys).c_str());
      }
      
      // Unisims
      for(int i_s=0;i_s<kUnisimMAX;i_s++){
        std::string sys = unisims_str.at(i_s);
        TH1D* h = (TH1D*)f_in->Get(("Vars/"+sys+"/BGSData/BGSData").c_str())->Clone("BGSData_c");
        h->Add((TH1D*)f_in->Get(("Vars/"+sys+"/"+gen+"/Pred").c_str()),-1);
        TH1D* h_bgs_data_tmp = (TH1D*)h_bgs_data->Clone("h_bgs_data_tmp");
        h_bgs_data_tmp->Add(h_pred,-1);
        TH2D *c,*fc;
        CalcCovUnisim(gen+"_"+sys,h_bgs_data_tmp,h,c,fc);
        h_cov_tot.back()->Add(c);
        h_cov_m[sys].push_back(c);
        h_cov_m[sys].back()->Write(("Cov_"+sys).c_str());
        delete h_bgs_data_tmp;
        delete h;
      }

      // Detvars
      if(add_detvars){
        TH1D* h_bgs_data_detvar_cv = (TH1D*)f_in->Get("Vars/DetvarCV/BGSData/BGSData")->Clone("BGSData_DetvarCV_c");
        h_bgs_data_detvar_cv->Add((TH1D*)f_in->Get(("Vars/DetvarCV/"+gen+"/Pred").c_str()),-1);

        for(int i_s=0;i_s<kDetvarMAX;i_s++){
          std::string sys = detvar_str.at(i_s);
          TH1D* h = (TH1D*)f_in->Get(("Vars/"+sys+"/BGSData/BGSData").c_str())->Clone("BGSData_c");
          h->Add((TH1D*)f_in->Get(("Vars/"+sys+"/"+gen+"/Pred").c_str()),-1);
          TH2D *c,*fc;
          CalcCovUnisim(gen+"_"+sys,h_bgs_data_detvar_cv,h,c,fc);
          h_cov_tot.back()->Add(c);
          h_cov_m[sys].push_back(c);
          h_cov_m[sys].back()->Write(("Cov_"+sys).c_str());
          delete h;
        }
      }

      // Set the errors on the Pred histogram from the diagonal of the
      // total covariance, then write it out
      for(int i=0;i<=h_pred->GetNbinsX()+1;i++)
        h_pred->SetBinError(i,std::sqrt(h_cov_tot.back()->GetBinContent(i,i)));
      h_pred->Write("Pred");

      h_cov_tot.back()->Write("Cov_Total");

      std::vector<TH1D*> h_fe_v;
      std::vector<std::string> legs;
      std::vector<int> cols;
      int col = 2;
      for(auto item : h_cov_m){
        std::string plot_dir_sys = plot_dir+item.first+"/";
        gSystem->Exec(("mkdir -p " + plot_dir_sys).c_str());
        pfs::Draw2DHist(item.second.back(),plot_dir_sys+"Cov_"+item.first+"_"+gen+".png");
        h_fe_v.push_back((TH1D*)h_pred->Clone(("h_fe_"+item.first+"_"+gen).c_str()));
        legs.push_back(item.first);
        cols.push_back(col);
        MakeFEHist(h_fe_v.back(),h_pred,item.second.back());
        h_fe_v.back()->Write(("FE_"+item.first).c_str());
        col++;
      }
      h_fe_v.push_back((TH1D*)h_pred->Clone(("h_fe_tot_"+gen).c_str()));
      MakeFEHist(h_fe_v.back(),h_pred,h_cov_tot.back());
      h_fe_v.back()->Write("FE_Total");
      legs.push_back("Total");
      cols.push_back(1);
      pfs::DrawUnstackedChannels(mchm,false,h_fe_v,cols,legs,draw_o,draw_u,false,false,plot_dir+"FE_"+gen+".png");

    } 

    f_in->Close();
    f_out->Close();

  }

}
