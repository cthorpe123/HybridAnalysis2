#include "TTree.h"
#include "TLeafF16.h"
#pragma link C++ class TLeafF16+;
#include "Funcs.h"
#include "PD_Funcs.h"
#include "WC_Funcs.h"
#include "LT_Funcs.h"
#include "BranchList.h"
#include "EnergyEstimatorFuncs.h"
#include "Systematics.h"
#include "PlotFuncs.h"
#include "MultiChannelHistograms.h"

using namespace syst;

// mode: proton multiplicity split, Inclusive, TrueNP or TrueRecoNP (see Funcs.h),
// empty uses $DIS_NP_MODE or Inclusive. Selects the channels and the Analysis directory.
void SysTest(std::string var_list="",std::string mode=""){

  if(mode != "") SetNPMode(mode);
  std::cout << "SysTest: mode " << NPMode() << ", reading from " << AnalysisDir() << std::endl;

  std::vector<std::string> vars = var_names;
  // Override the variable list from the command line, e.g. root 'Macro.C("MuonMom,W")'
  if(var_list != "") vars = SplitString(var_list);

  bool draw_underflow = true;
  bool draw_overflow = true;
  bool add_detvars = true;
  bool blinded = true;
  bool show_truth = true;

  std::string dir = show_truth ? "Truth" : "Reco"; 
  std::string plot = show_truth ? "Signal" : "Tot";

  std::vector<std::string> channels_t = TrueChannels();
  std::vector<std::string> channels_r = RecoChannels();
  // Plots are made for each channel of the space being shown
  std::vector<std::string> channels = show_truth ? channels_t : channels_r;

  for(size_t i_f=0;i_f<vars.size();i_f++){

    std::string label = vars.at(i_f);

    // Skip variables whose histograms haven't been generated
    const std::string rootfiles = AnalysisDir()+"/"+label+"/rootfiles/";
    std::vector<std::string> required = {rootfiles+"Histograms.root"};
    if(add_detvars) required.push_back(rootfiles+"Detvars.root");
    if(!FilesExist(required,label)) continue;

    TFile* f_in_hist = TFile::Open((rootfiles+"Histograms.root").c_str());
    TFile* f_in_detvar = add_detvars ? TFile::Open((rootfiles+"Detvars.root").c_str()) : nullptr;
 
    hist::MultiChannelHistogramManager mchm(label,true);
    mchm.SetTrueChannelList(channels_t);
    mchm.SetRecoChannelList(channels_r);
    mchm.LoadTemplates();

    for(std::string ch : channels){

      // Plots for each channel go in their own subdirectory unless running inclusively,
      // histogram names get the same suffix to keep them unique
      const std::string ch_dir = ch == "All" ? "" : ch + "/";
      const std::string sfx = ch == "All" ? "" : "_" + ch;

      std::string plot_dir = AnalysisDir()+"/"+label+"/Plots/SysTest/" + dir + "/" + ch_dir;
      gSystem->Exec(("mkdir -p "+plot_dir).c_str());

      std::string sub = dir+"/Cov/Total/"; 

      // Print total covariance and total fractional covariance
      TH2D* h_Cov = static_cast<TH2D*>(f_in_hist->Get((sub+"Cov_"+plot).c_str()));
      mchm.Restore(h_Cov,ch,show_truth);
      pfs::Draw2DHist(h_Cov,plot_dir+"Cov.png");

      TH2D* h_FCov = static_cast<TH2D*>(f_in_hist->Get((sub+"FCov_"+plot).c_str()));
      mchm.Restore(h_FCov,ch,show_truth);
      pfs::Draw2DHist(h_FCov,plot_dir+"FCov.png");

      TH2D* h_Corr = CalcCorrelationMatrix("",h_Cov);
      mchm.Restore(h_Corr,ch,show_truth);
      pfs::Draw2DHist(h_Corr,plot_dir+"Corr.png");

      // Print Genie, Flux and Reint covariance and fractional covariance
      for(int i_s=0;i_s<kSystMAX;i_s++){
        plot_dir = AnalysisDir()+"/"+label+"/Plots/SysTest/"+dir+"/"+ch_dir;
        sub = dir+"/Cov/"+sys_str.at(i_s)+"/"; 
        TH2D* h = static_cast<TH2D*>(f_in_hist->Get((sub+"Cov_"+plot).c_str()));
        mchm.Restore(h,ch,show_truth);
        pfs::Draw2DHist(h,plot_dir+"Cov_"+sys_str.at(i_s)+".png");
        TH2D* hf = static_cast<TH2D*>(f_in_hist->Get((sub+"FCov_"+plot).c_str()));
        mchm.Restore(hf,ch,show_truth);
        pfs::Draw2DHist(hf,plot_dir+"FCov_"+sys_str.at(i_s)+".png");
        TH2D* h2 = CalcCorrelationMatrix(sys_str.at(i_s),h);
        mchm.Restore(h2,ch,show_truth);
        pfs::Draw2DHist(h2,plot_dir+"Corr_"+sys_str.at(i_s)+".png");
        delete h;
        delete hf;
        delete h2;
      }

      // Print unisim covariance and fractional covariance
      for(int i_s=0;i_s<kUnisimMAX;i_s++){
        plot_dir = AnalysisDir()+"/"+label+"/Plots/SysTest/"+dir+"/"+ch_dir;
        sub = dir+"/Cov/"+unisims_str.at(i_s)+"/"; 
        TH2D* h = static_cast<TH2D*>(f_in_hist->Get((sub+"Cov_"+plot).c_str()));
        mchm.Restore(h,ch,show_truth);
        pfs::Draw2DHist(h,plot_dir+"Cov_"+unisims_str.at(i_s)+".png");
        TH2D* hf = static_cast<TH2D*>(f_in_hist->Get((sub+"FCov_"+plot).c_str()));
        mchm.Restore(hf,ch,show_truth);
        pfs::Draw2DHist(hf,plot_dir+"FCov_"+unisims_str.at(i_s)+".png");
        TH2D* h2 = CalcCorrelationMatrix(unisims_str.at(i_s),h);
        mchm.Restore(h2,ch,show_truth);
        pfs::Draw2DHist(h2,plot_dir+"Corr_"+unisims_str.at(i_s)+".png");
        delete h;
        delete hf;
        delete h2;
      }

      // Print the stat error covariance and fractional covariance
      plot_dir = AnalysisDir()+"/"+label+"/Plots/SysTest/"+dir+"/"+ch_dir;
      TH2D* h_Cov_MCStat = static_cast<TH2D*>(f_in_hist->Get((dir+"/Cov/MCStat/Cov_"+plot).c_str()));
      mchm.Restore(h_Cov_MCStat,ch,show_truth);
      pfs::Draw2DHist(h_Cov_MCStat,plot_dir+"Cov_MCStat.png");

      TH2D* h_FCov_MCStat = static_cast<TH2D*>(f_in_hist->Get((dir+"/Cov/MCStat/FCov_"+plot).c_str()));
      mchm.Restore(h_FCov_MCStat,ch,show_truth);
      pfs::Draw2DHist(h_FCov_MCStat,plot_dir+"FCov_MCStat.png");

      TH2D* h_Cov_EstDataStat = static_cast<TH2D*>(f_in_hist->Get((dir+"/Cov/EstDataStat/Cov_"+plot).c_str()));
      mchm.Restore(h_Cov_EstDataStat,ch,show_truth);
      pfs::Draw2DHist(h_Cov_EstDataStat,plot_dir+"Cov_EstDataStat.png");

      TH2D* h_FCov_EstDataStat = static_cast<TH2D*>(f_in_hist->Get((dir+"/Cov/EstDataStat/FCov_"+plot).c_str()));
      mchm.Restore(h_FCov_EstDataStat,ch,show_truth);
      pfs::Draw2DHist(h_FCov_EstDataStat,plot_dir+"FCov_EstDataStat.png");

      // Print the total detector covariance and fractional covariance
      TH2D *h_Cov_Detvar = nullptr,*h_FCov_Detvar = nullptr;
      if(add_detvars){
        h_Cov_Detvar = (TH2D*)f_in_detvar->Get((dir+"/Cov/Total/Cov_"+plot).c_str());  
        mchm.Restore(h_Cov_Detvar,ch,show_truth);
        pfs::Draw2DHist(h_Cov_Detvar,plot_dir+"Cov_Detvar.png");
        h_FCov_Detvar = (TH2D*)f_in_detvar->Get((dir+"/Cov/Total/FCov_"+plot).c_str());  
        mchm.Restore(h_FCov_Detvar,ch,show_truth);
        pfs::Draw2DHist(h_FCov_Detvar,plot_dir+"FCov_Detvar.png");
      } 

      plot_dir = AnalysisDir()+"/"+label+"/Plots/SysTest/"+dir+"/"+ch_dir;
      std::vector<TH1D*> h_FE;
      std::vector<int> colors;
      std::vector<std::string> legs;
      for(int i_s=0;i_s<kSystMAX;i_s++){
        sub = dir+"/Cov/"+sys_str.at(i_s)+"/"; 
        h_FE.push_back((TH1D*)f_in_hist->Get((dir+"/CV/h_"+plot).c_str())->Clone(("h_FE_"+sys_str.at(i_s)+sfx).c_str()));
        mchm.Restore(h_FE.back(),ch,show_truth);
        colors.push_back(sys_color.at(i_s));
        legs.push_back(sys_str.at(i_s));
        TH2D* h = static_cast<TH2D*>(f_in_hist->Get((sub+"FCov_"+plot).c_str()));
        mchm.Restore(h,ch,show_truth);
        for(int i=0;i<h_FE.back()->GetNbinsX()+2;i++) h_FE.back()->SetBinContent(i,sqrt(h->GetBinContent(i,i)));
        delete h;
      }

      // Cloned from the already restored h_FCov, so no Restore needed
      TH2D* h_unisim = (TH2D*)h_FCov->Clone(("h_unisim"+sfx).c_str());
      h_unisim->Reset();
      for(int i_s=0;i_s<kUnisimMAX;i_s++){
        TH2D* h = (TH2D*)f_in_hist->Get((dir+"/Cov/"+unisims_str.at(i_s)+"/FCov_"+plot).c_str());
        mchm.Restore(h,ch,show_truth);
        h_unisim->Add(h);
        delete h;
      }
      h_FE.push_back((TH1D*)f_in_hist->Get((dir+"/CV/h_"+plot).c_str())->Clone(("h_FE_Unisim"+sfx).c_str()));
      mchm.Restore(h_FE.back(),ch,show_truth);
      for(int i=0;i<h_FE.back()->GetNbinsX()+2;i++) h_FE.back()->SetBinContent(i,sqrt(h_unisim->GetBinContent(i,i)));
      colors.push_back(unisim_color);
      legs.push_back("Unisim");

      h_FE.push_back((TH1D*)f_in_hist->Get((dir+"/CV/h_"+plot).c_str())->Clone(("h_FE_MCStat"+sfx).c_str()));
      mchm.Restore(h_FE.back(),ch,show_truth);
      for(int i=0;i<h_FE.back()->GetNbinsX()+2;i++) h_FE.back()->SetBinContent(i,sqrt(h_FCov_MCStat->GetBinContent(i,i)));
      colors.push_back(stat_color[kMCStat]);
      legs.push_back("MCStat");

      h_FE.push_back((TH1D*)f_in_hist->Get((dir+"/CV/h_"+plot).c_str())->Clone(("h_FE_EstDataStat"+sfx).c_str()));
      mchm.Restore(h_FE.back(),ch,show_truth);
      for(int i=0;i<h_FE.back()->GetNbinsX()+2;i++) h_FE.back()->SetBinContent(i,sqrt(h_FCov_EstDataStat->GetBinContent(i,i)));
      colors.push_back(special_color[kEstDataStat]);
      legs.push_back("EstDataStat");

      if(add_detvars){
        h_FE.push_back((TH1D*)f_in_hist->Get((dir+"/CV/h_"+plot).c_str())->Clone(("h_Detvar"+sfx).c_str()));
        mchm.Restore(h_FE.back(),ch,show_truth);
        for(int i=0;i<h_FE.back()->GetNbinsX()+2;i++) h_FE.back()->SetBinContent(i,sqrt(h_FCov_Detvar->GetBinContent(i,i)));
        colors.push_back(detvar_color);
        legs.push_back("Detvar");
      }

      h_FE.push_back((TH1D*)f_in_hist->Get((dir+"/CV/h_"+plot).c_str())->Clone(("h_FE_Total"+sfx).c_str()));
      mchm.Restore(h_FE.back(),ch,show_truth);
      for(int i=0;i<h_FE.back()->GetNbinsX()+2;i++) h_FE.back()->SetBinContent(i,add_detvars ? sqrt(h_FCov->GetBinContent(i,i) + h_FCov_Detvar->GetBinContent(i,i)) : sqrt(h_FCov->GetBinContent(i,i)));
      colors.push_back(1);
      legs.push_back("Total");

      pfs::DrawUnstacked(h_FE,colors,legs,draw_overflow,draw_underflow,false,false,plot_dir+"FE.png");

      // Plot comparing the unisim errors to one another
      colors.clear();
      legs.clear();
      h_FE.clear();
      for(int i_s=0;i_s<kUnisimMAX;i_s++){
        h_FE.push_back((TH1D*)f_in_hist->Get((dir+"/CV/h_"+plot).c_str())->Clone(("h_FE_"+unisims_str.at(i_s)+sfx).c_str()));
        mchm.Restore(h_FE.back(),ch,show_truth);
        TH2D* h = (TH2D*)f_in_hist->Get((dir+"/Cov/"+unisims_str.at(i_s)+"/FCov_"+plot).c_str()); 
        mchm.Restore(h,ch,show_truth);
        for(int i=0;i<h_FE.back()->GetNbinsX()+2;i++) h_FE.back()->SetBinContent(i,sqrt(h->GetBinContent(i,i)));
        colors.push_back(i_s+2);
        legs.push_back(unisims_str.at(i_s));
        delete h;
      } 
      
      pfs::DrawUnstacked(h_FE,colors,legs,draw_overflow,draw_underflow,false,false,plot_dir+"FE_Unisim.png");

      // Plot comparing the detvar uncertainties to one another
      if(add_detvars){
        colors.clear();
        legs.clear();
        h_FE.clear();
        for(int i_s=0;i_s<kDetvarMAX;i_s++){
          h_FE.push_back((TH1D*)f_in_detvar->Get((dir+"/CV/h_"+plot).c_str())->Clone(("h_FE_"+detvar_str.at(i_s)+sfx).c_str()));
          mchm.Restore(h_FE.back(),ch,show_truth);
          TH2D* h = (TH2D*)f_in_detvar->Get((dir+"/Cov/"+detvar_str.at(i_s)+"/FCov_"+plot).c_str()); 
          mchm.Restore(h,ch,show_truth);
          for(int i=0;i<h_FE.back()->GetNbinsX()+2;i++) h_FE.back()->SetBinContent(i,sqrt(h->GetBinContent(i,i)));
          colors.push_back(i_s+2);
          legs.push_back(detvar_str.at(i_s));
          delete h;
        }
        pfs::DrawUnstacked(h_FE,colors,legs,draw_overflow,draw_underflow,false,false,plot_dir+"FE_Detvar.png");
      }

    } // channels
 
  }

}
