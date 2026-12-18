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
#include "DetvarHistograms.h"
#include "PlotFuncs.h"
#include "MultiChannelHistograms.h"

using namespace syst;

// mode: proton multiplicity split, Inclusive, TrueNP or TrueRecoNP (see Funcs.h),
// empty uses $DIS_NP_MODE or Inclusive. Selects the channels and the Analysis directory.
void CheckDetvars(std::string var_list="",std::string mode=""){

  if(mode != "") SetNPMode(mode);
  std::cout << "CheckDetvars: mode " << NPMode() << ", reading from " << AnalysisDir() << std::endl;

  // Label and set the branches defining the selection and systematics
  bool draw_truth = true;
  bool draw_hist = false; // Grab the CV from the non-detvar file
  bool draw_o=true,draw_u=true;

  std::vector<std::string> channels_t = TrueChannels();
  std::vector<std::string> channels_r = RecoChannels();

  //std::vector<std::string> vars = {"Enu","MuonMom","MuonCosTheta","LeadProtonKE","ProtonKE","LeadPionE","Norm"};
  std::vector<std::string> vars = var_names;
  // Override the variable list from the command line, e.g. root 'Macro.C("MuonMom,W")'
  if(var_list != "") vars = SplitString(var_list);

  for(std::string label : vars){

    // Skip variables whose histograms haven't been generated
    const std::string rootfiles = AnalysisDir()+"/"+label+"/rootfiles/";
    std::vector<std::string> required = {rootfiles+"Detvars.root"};
    if(draw_hist) required.push_back(rootfiles+"Histograms.root");
    if(!FilesExist(required,label)) continue;

    std::string plot_dir = AnalysisDir()+"/"+label+"/Plots/CheckDetvars/";
    gSystem->Exec(("mkdir -p "+plot_dir).c_str());

    TFile* f_in = TFile::Open((rootfiles+"Detvars.root").c_str());
    TFile* f_in_hist = draw_hist ? TFile::Open((rootfiles+"Histograms.root").c_str()) : nullptr;
 
    hist::MultiChannelHistogramManager mchm(label,true);
    mchm.SetTrueChannelList(channels_t);
    mchm.SetRecoChannelList(channels_r);
    mchm.LoadTemplates();

    std::vector<TH1D*> h_v;
    std::vector<int> fill_colors;
    std::vector<std::string> legs;

    // Reco space plots, one set per reco channel
    for(std::string ch : channels_r){

      // Plot names get a channel suffix unless running inclusively
      const std::string sfx = ch == "All" ? "" : "_"+ch;

      h_v.clear();
      fill_colors.clear();
      legs.clear();

      h_v.push_back((TH1D*)f_in->Get("Reco/CV/h_Tot"));
      mchm.Restore(h_v.back(),ch,false);
      fill_colors.push_back(1);
      legs.push_back("CV");

      for(size_t i_s=0;i_s<detvar_str.size();i_s++){
        std::string var = detvar_str.at(i_s);
        h_v.push_back((TH1D*)f_in->Get(("Reco/Vars/"+var+"/h_Tot").c_str()));
        mchm.Restore(h_v.back(),ch,false);
        fill_colors.push_back(i_s+2);
        legs.push_back(var);
      }

      if(draw_hist){
        h_v.push_back((TH1D*)f_in_hist->Get("Reco/CV/h_Tot")->Clone(("h_CV_Reco_Tot_Hist"+sfx).c_str()));
        mchm.Restore(h_v.back(),ch,false);
        h_v.back()->SetLineStyle(2);
        fill_colors.push_back(1);
        legs.push_back("CV HIST");
      }

      pfs::DrawUnstacked(h_v,fill_colors,legs,draw_o,draw_u,false,true,plot_dir+"Reco"+sfx+".png"); 

      h_v.clear();

      // Draw the shape of the selected background
      h_v.push_back((TH1D*)f_in->Get("Reco/CV/h_AllBG"));
      mchm.Restore(h_v.back(),ch,false);
      h_v.back()->Scale(1.0/IntegralWithOU(h_v.back()));

      for(size_t i_s=0;i_s<detvar_str.size();i_s++){
        std::string var = detvar_str.at(i_s);
        h_v.push_back((TH1D*)f_in->Get(("Reco/Vars/"+var+"/h_AllBG").c_str()));
        mchm.Restore(h_v.back(),ch,false);
        h_v.back()->Scale(1.0/IntegralWithOU(h_v.back()));
      }

      if(draw_hist){
        h_v.push_back((TH1D*)f_in_hist->Get("Reco/CV/h_AllBG")->Clone(("h_CV_Reco_AllBG_Hist"+sfx).c_str()));
        mchm.Restore(h_v.back(),ch,false);
        h_v.back()->SetLineStyle(2);
        h_v.back()->Scale(1.0/IntegralWithOU(h_v.back()));
      }

      pfs::DrawUnstacked(h_v,fill_colors,legs,draw_o,draw_u,false,true,plot_dir+"AllBGShape"+sfx+".png");

    }

    // Truth space plots, one set per truth channel
    if(draw_truth){

      for(std::string ch : channels_t){

        const std::string sfx = ch == "All" ? "" : "_"+ch;

        h_v.clear();
        h_v.push_back((TH1D*)f_in->Get("Truth/CV/h_Signal"));
        mchm.Restore(h_v.back(),ch,true);
        for(size_t i_s=0;i_s<detvar_str.size();i_s++){
          std::string var = detvar_str.at(i_s);
          h_v.push_back((TH1D*)f_in->Get(("Truth/Vars/"+var+"/h_Signal").c_str()));
          mchm.Restore(h_v.back(),ch,true);
        } 

        if(draw_hist){
          h_v.push_back((TH1D*)f_in_hist->Get("Truth/CV/h_Signal")->Clone(("h_CV_Truth_Signal_Hist"+sfx).c_str()));
          h_v.back()->SetLineStyle(2);
          mchm.Restore(h_v.back(),ch,true);
        }

        pfs::DrawUnstacked(h_v,fill_colors,legs,draw_o,draw_u,false,false,plot_dir+"Truth"+sfx+".png"); 

        // Draw the efficiency afo truth variable - project over every reco bin
        // (all reco channels) so selected events migrating between channels count
        h_v.clear();

        TH2D* h_CV_Response_Signal = (TH2D*)f_in->Get("Response/CV/h_Signal");
        int bins = h_CV_Response_Signal->GetNbinsY()+1;
        h_v.push_back(h_CV_Response_Signal->ProjectionX(("h_CV_Eff"+sfx).c_str(),0,bins)); 
        mchm.Restore(h_v.back(),ch,true);

        for(size_t i_s=0;i_s<detvar_str.size();i_s++){
          std::string var = detvar_str.at(i_s);
          TH2D* h_Var_Response_Signal = (TH2D*)f_in->Get(("Response/Vars/"+var+"/h_Signal").c_str());
          h_v.push_back(h_Var_Response_Signal->ProjectionX(("h_"+var+"_Eff"+sfx).c_str(),0,bins));
          mchm.Restore(h_v.back(),ch,true);
        } 

        if(draw_hist){
          TH2D* h_CV_Hist_Response_Signal = (TH2D*)f_in_hist->Get("Response/CV/h_Signal");
          h_v.push_back(h_CV_Hist_Response_Signal->ProjectionX(("h_CV_Hist_Eff"+sfx).c_str(),0,bins));
          mchm.Restore(h_v.back(),ch,true);
          h_v.back()->SetLineStyle(2);
        }

        pfs::DrawUnstacked(h_v,fill_colors,legs,draw_o,draw_u,false,false,plot_dir+"Efficiency"+sfx+".png"); 

      }

    }

  }

}
