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
void MakePrediction(std::string var_list="",std::string mode=""){

  if(mode != "") SetNPMode(mode);
  std::cout << "MakePrediction: mode " << NPMode() << ", reading from " << AnalysisDir() << std::endl;

  bool add_detvars = true;
  bool blinded = true;
  bool draw_underflow = true;
  bool draw_overflow = true;
  bool dbbw = true;
  bool draw_truth = true;

  std::vector<std::string> vars = {"MuonMom"/*,"MuonCosTheta","LeadProtonKE"*/};
  //std::vector<std::string> vars = {"NPi"};
  //std::vector<std::string> vars = var_names;
  vars.push_back("Enu");
  //vars.push_back("Norm");  
  // Override the variable list from the command line, e.g. root 'Macro.C("MuonMom,W")'
  if(var_list != "") vars = SplitString(var_list);
  std::vector<std::string> channels_t = TrueChannels();
  std::vector<std::string> channels_r = RecoChannels();

  for(size_t i_f=0;i_f<vars.size();i_f++){
    std::string label = vars.at(i_f);

    // Skip variables whose histograms haven't been generated
    const std::string rootfiles = AnalysisDir()+"/"+label+"/rootfiles/";
    std::vector<std::string> required = {rootfiles+"Histograms.root"};
    if(add_detvars) required.push_back(rootfiles+"Detvars.root");
    if(!FilesExist(required,label)) continue;

    TFile* f_in_hist = TFile::Open((rootfiles+"Histograms.root").c_str());
    TFile* f_in_detvar = add_detvars ? TFile::Open((rootfiles+"Detvars.root").c_str()) : nullptr;

    std::string dir = draw_truth ? "Truth" : "Reco"; 

    hist::MultiChannelHistogramManager mchm(label,draw_truth);
    mchm.SetTrueChannelList(channels_t);
    mchm.SetRecoChannelList(channels_r);
    mchm.LoadTemplates();

    std::vector<std::string> channels  = draw_truth ? channels_t : channels_r;

    for(std::string ch : channels){

      // Build the CV prediction
      TH1D* h_CV_Tot = draw_truth ? (TH1D*)f_in_hist->Get("Truth/CV/h_Signal") : (TH1D*)f_in_hist->Get("Reco/CV/h_Tot");
      mchm.Restore(h_CV_Tot,ch,draw_truth);

      std::vector<TH1D*> h_CV;
      std::vector<int> fill_colors;
      std::vector<std::string> legs;
      for(size_t i_c=0;i_c<categories.size();i_c++){
        if(i_c == kData) continue;
        if(draw_truth && i_c != kSignal) continue;
        h_CV.push_back((TH1D*)f_in_hist->Get((dir+"/CV/h_"+categories.at(i_c)).c_str()));
        mchm.Restore(h_CV.back(),ch,draw_truth);
        fill_colors.push_back(cat_colors[i_c]); 
        legs.push_back(categories.at(i_c));
      }

      TH2D* h_Cov = draw_truth ? (TH2D*)f_in_hist->Get("Truth/Cov/Total/Cov_Signal") : (TH2D*)f_in_hist->Get("Reco/Cov/Total/Cov_Tot");
      mchm.Restore(h_Cov,ch,draw_truth);

      // Detvar prediction isn't guaranteed to match CV's exposure - use FCov and scale
      // (restored first so it is scaled by the CV of this channel)
      if(add_detvars){
        TH2D* h_FCov_Detvar = draw_truth ? (TH2D*)f_in_hist->Get("Truth/Cov/Total/FCov_Signal") : (TH2D*)f_in_hist->Get("Reco/Cov/Total/FCov_Tot");
        mchm.Restore(h_FCov_Detvar,ch,draw_truth);
        MakeCov(h_FCov_Detvar,h_CV_Tot);
        h_Cov->Add(h_FCov_Detvar); 
      }

      for(int i=0;i<h_CV_Tot->GetNbinsX()+2;i++) h_CV_Tot->SetBinError(i,sqrt(h_Cov->GetBinContent(i,i)));

      // If not blindded, load the data
      TH1D* h_Data = nullptr;
      if(!blinded && !draw_truth){
        h_Data = (TH1D*)f_in_hist->Get("Reco/CV/h_Data");
        mchm.Restore(h_Data,ch,false);
      }

      std::string plot_dir = AnalysisDir()+"/"+label+"/Plots/MakePrediction/";
      gSystem->Exec(("mkdir -p "+plot_dir).c_str());
      std::string name = draw_truth ? plot_dir+"Pred_Truth_"+ch+".png" : plot_dir+"Pred_"+ch+".png";
      pfs::DrawStacked(h_CV,fill_colors,legs,h_CV_Tot,h_Data,draw_overflow,draw_underflow,dbbw,name,{0,-1});

    }

    f_in_hist->Close();

  }

}
