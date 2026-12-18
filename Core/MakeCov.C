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
#include "MultiChannelHistograms.h"
#include "WeightFuncs.h"

// var_list: comma separated list of variables to process, e.g. "MuonMom,W"
// "all" processes everything in var_names, empty uses the default list below
// mode: proton multiplicity split, Inclusive, TrueNP or TrueRecoNP (see Funcs.h),
// empty uses $DIS_NP_MODE or Inclusive. Selects the channels and the output Analysis directory.
void MakeCov(std::string var_list="",std::string mode=""){

  if(mode != "") SetNPMode(mode);
  std::cout << "MakeCov: mode " << NPMode() << ", writing to " << AnalysisDir() << std::endl;

  bool make_spec_univ = true;

  std::string in_dir = "/exp/uboone/data/users/cthorpe/DIS/Lanpandircell/retupled/";
  std::vector<std::string> files_v = {
    
    "run1/Filtered_Merged_checkout_MCC9.10_Run123_v10_04_07_20_BNB_nu_overlay_surprise_reco2_hist_1.root",
    "run1/Filtered_Merged_checkout_MCC9.10_Run123_v10_04_07_20_BNB_beam_on_data_surprise_reco2_hist_1.root",
    "run1/Filtered_Merged_checkout_MCC9.10_Run123_v10_04_07_23_BNB_dirt_overlay_surprise_reco2_hist_1.root",
    "run1/Filtered_Merged_checkout_MCC9.10_Run123_v10_04_07_20_BNB_beam_off_data_surprise_reco2_hist_1.root",

    "run3/Filtered_Merged_checkout_MCC9.10_Run123_v10_04_07_20_BNB_nu_overlay_surprise_reco2_hist_3.root",
    "run3/Filtered_Merged_checkout_MCC9.10_Run123_v10_04_07_20_BNB_beam_on_data_surprise_reco2_hist_3.root",
    "run3/Filtered_Merged_checkout_MCC9.10_Run123_v10_04_07_23_BNB_dirt_overlay_surprise_reco2_hist_3.root",
    "run3/Filtered_Merged_checkout_MCC9.10_Run123_v10_04_07_20_BNB_beam_off_data_surprise_reco2_hist_3.root",    

    "run4b/Filtered_Merged_checkout_MCC9.10_Run4b_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist.root",
    "run4b/Filtered_Merged_checkout_MCC9.10_Run4b_v10_04_07_20_BNB_beam_on_metapatch_retuple_retuple_hist.root",
    "run4b/Filtered_Merged_checkout_MCC9.10_Run4b_v10_04_07_09_BNB_dirt_surpise_reco2_hist.root",
    "run4b/Filtered_Merged_checkout_MCC9.10_Run4b_v10_04_07_20_BNB_beam_off_metapatch_retuple_retuple_hist.root",
    
    "run4c/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist_4c.root",
    "run4c/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_14_BNB_beam_on_surprise_reco2_hist_4c.root",
    "run4c/Filtered_Merged_checkout_MCC9.10_Run4a4c4d5_v10_04_07_13_BNB_dirt_overlay_surprise_reco2_hist_4c.root",
    "run4c/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_14_BNB_beam_off_surprise_reco2_hist_4c.root",

    "run4d/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist_4d.root",
    "run4d/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_14_BNB_beam_on_surprise_reco2_hist_4d.root",
    "run4d/Filtered_Merged_checkout_MCC9.10_Run4a4c4d5_v10_04_07_13_BNB_dirt_overlay_surprise_reco2_hist_4d.root",
    "run4d/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_14_BNB_beam_off_surprise_reco2_hist_4d.root",
    
    "run5/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist_5.root",
    "run5/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_14_BNB_beam_on_surprise_reco2_hist_5.root",
    "run5/Filtered_Merged_checkout_MCC9.10_Run4a4c4d5_v10_04_07_13_BNB_dirt_overlay_surprise_reco2_hist_5.root",
    "run5/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_14_BNB_beam_off_surprise_reco2_hist_5.root"
  };

  std::vector<std::string> channels_t = TrueChannels();
  std::vector<std::string> channels_r = RecoChannels();

  std::vector<std::string> vars = {"MuonMom"};
  //std::vector<std::string> vars = var_names;
  if(var_list == "all") vars = var_names;
  else if(var_list != "") vars = SplitString(var_list);
  std::vector<std::string> int_vars = {"NProt","NPi","NSh","NPi0"};

  std::map<std::string,hist::MultiChannelHistogramManager> h_m;
  for(std::string var : vars){
    h_m.emplace(var,hist::MultiChannelHistogramManager(var,true));
    h_m.at(var).SetTrueChannelList(channels_t);
    h_m.at(var).SetRecoChannelList(channels_r);
    h_m.at(var).KeepAll();
    if(var != "Norm" && !in_vec(int_vars,var)) h_m.at(var).LoadTemplates();
    else if(var == "Norm") h_m.at(var).SetTemplates("",1,0,1,1,0,1);
    else if(var != "NProt") h_m.at(var).SetTemplates("",3,-0.5,2.5,3,-0.5,2.5); 
    else h_m.at(var).SetTemplates("",3,0.5,3.5,3,0.5,3.5); 
    h_m.at(var).MakeHM();
  } 

  if(make_spec_univ){
    weight::SetWeightFuncs();
    for(std::string var : vars){
      for(const auto& wf_label : weight::r_m){ 
        for(int i=0;i<weight::spline_pts;i++){
          h_m.at(var).AddSpecialUniv(wf_label.first+"_"+std::to_string(i));
        }
      }
    }
  }

  // Spec universe weights used for samples without stored weight functions - all set to 1
  std::map<std::string,std::vector<double>> unit_weight_m;
  for(const auto& w : weight::r_m) unit_weight_m[w.first] = std::vector<double>(weight::spline_pts,1.0);
  
  for(int i_f=0;i_f<files_v.size();i_f++){

    std::string file = in_dir + files_v.at(i_f);

    TFile* f_in = nullptr;
    TTree* t_in = nullptr;
    bool is_overlay,load_syst;
    LoadTreeFiltered(file,f_in,t_in,is_overlay,load_syst);

    // Use the weight functions stored in the ntuple (CV overlays only), otherwise set them all to 1
    const bool has_weight_funcs = t_in->GetBranch("weight_funcs") != nullptr;
    if(make_spec_univ && has_weight_funcs){
      t_in->GetEntry(0);
      for(const auto& w : unit_weight_m)
        if(weight_funcs->find(w.first) == weight_funcs->end()) 
          throw std::invalid_argument("Weight function " + w.first + " missing from " + file + ", rerun Filter.C");
    }

    for(int ievent=0;ievent<t_in->GetEntries();ievent++){

      //if(ievent > 20000) break;
      if (ievent % 1000 == 0) std::cout << "  " << ievent << " / " << t_in->GetEntries() << "\r" << std::flush;
      t_in->GetEntry(ievent);
      
      // Split by proton multiplicity (both "All" in Inclusive mode)
      std::string channel_t = is_signal_t ? TrueChannel(nprot_t) : "All";
      std::string channel_h8 = sel_h8 ? RecoChannel(nprot_h8) : "All";

      // Fill the histograms
      for(const auto &item : h_m){
        std::string var = item.first;
        if(vars_t->find(var) == vars_t->end()) throw std::invalid_argument("Variable " + var + " missing from true var map");
        if(vars_h8->find(var) == vars_h8->end()) throw std::invalid_argument("Variable " + var + " missing from reco var map");
        const double& t = vars_t->at(var);
        const double& r = vars_h8->at(var);
        h_m.at(var).FillHistograms2D(is_signal_t,sel_h8,t,r,load_syst,channel_t,channel_h8);
        
        for(const auto &w : unit_weight_m){ 
          const std::vector<double>& wv = has_weight_funcs ? weight_funcs->at(w.first) : w.second;
          for(int i=0;i<weight::spline_pts;i++){
            h_m.at(var).FillSpecialHistograms2D(w.first+"_"+std::to_string(i),is_signal_t,sel_h8,t,r,wv.at(i),channel_t,channel_h8);
          }
        }
        
      }

    }

  }

  for(const auto &item : h_m){
    std::string var = item.first;
    h_m.at(var).Write("Histograms.root");
  }

}

