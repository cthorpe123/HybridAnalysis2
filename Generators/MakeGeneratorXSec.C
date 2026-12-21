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
using namespace binning;

// mode: proton multiplicity split, Inclusive, TrueNP or TrueRecoNP (see Funcs.h),
// empty uses $DIS_NP_MODE or Inclusive. Selects the channels and the Analysis directory.
// When split, GeneratorXSec.root holds all of the truth channels together in the numeric
// binning scheme used by Histograms.root, the plots are drawn separately for each channel.
void MakeGeneratorXSec(std::string var_list="",std::string mode=""){

  if(mode != "") SetNPMode(mode);
  std::cout << "MakeGeneratorXSec: mode " << NPMode() << ", writing to " << AnalysisDir() << std::endl;

  bool load_asimov = true;
  std::vector<std::string> vars = var_names;
  // Override the variable list from the command line, e.g. root 'Macro.C("MuonMom,W")'
  if(var_list != "") vars = SplitString(var_list);
  bool dbbw = true;
  bool draw_o = false;
  bool draw_u = false;
  
  std::vector<std::string> generators = {"v3.0.6","Untunedv3.0.6","NuWro","GiBUU"};
  std::vector<int> styles = {1,2,3,4,6,7};

  // Skip variables whose binning templates / histograms haven't been generated.
  // Done up front so we don't loop over the generator files for nothing.
  std::vector<std::string> vars_found;
  for(const std::string& var : vars){
    const std::string rootfiles = AnalysisDir()+"/"+var+"/rootfiles/";
    std::vector<std::string> required = {rootfiles+"BinningTemplate.root",rootfiles+"TruthBinningTemplate.root"};
    if(load_asimov) required.push_back(rootfiles+"Histograms.root");
    if(FilesExist(required,var)) vars_found.push_back(var);
  }
  vars = vars_found;
  if(vars.empty()){
    std::cout << "MakeGeneratorXSec: none of the variables have the required files, nothing to do" << std::endl;
    return;
  }

  std::map<std::string, std::map<std::string, TH1D*>> h_m;
  std::map<std::string,std::map<std::string,TH2D*>> h_m_2d;
  std::map<std::string,hist::MultiChannelHistogramManager> mchm_m;

  for(const std::string& var : vars){
    mchm_m.emplace(var,hist::MultiChannelHistogramManager(var,true));
    mchm_m.at(var).SetTrueChannelList(TrueChannels());
    mchm_m.at(var).SetRecoChannelList(RecoChannels());
    mchm_m.at(var).LoadTemplates();

    // Empty histogram with the binning of the truth space, restored to that of the variable
    // unless there are several channels
    TH1D* h_tmp = mchm_m.at(var).MakeNumericHist("h_tmp_"+var,true);
    mchm_m.at(var).RestoreUnlessSplit(h_tmp,true);
    std::vector<double> bin_edges;
    for(int i_b=1;i_b<h_tmp->GetNbinsX()+2;i_b++) bin_edges.push_back(h_tmp->GetBinLowEdge(i_b));
    auto* xbins = &bin_edges[0];
    for(const std::string& gen : generators){
      h_m[var][gen] = (TH1D*)h_tmp->Clone(("h_xsec_"+var+"_"+gen).c_str());
      h_m_2d[var][gen] = new TH2D(("h_xsec_2D_"+var+"_"+gen).c_str(),";True Neutrino Energy (GeV)",200,0.0,3.0,bin_edges.size()-1,&bin_edges[0]);
      h_m_2d[var][gen]->GetYaxis()->SetTitle(h_tmp->GetXaxis()->GetTitle());
      h_m[var][gen]->SetDirectory(0);
      h_m_2d[var][gen]->SetDirectory(0);
    }
  }

  std::string in_dir = "/exp/uboone/data/users/cthorpe/DIS/Generators/";
  
  std::vector<std::string> files_v = {
    "GENIEEvents.root",
    "GENIEEvents.root",
    "NuWroEvents.root",
    "GiBUU_allEvents.root"
  };

  for(int i_f=0;i_f<(int)files_v.size();i_f++){

    std::string file = in_dir + files_v.at(i_f);
    std::string gen = generators.at(i_f);

    TFile* f_in = nullptr;
    TTree* t_in = nullptr;
    LoadGeneratorTree(file,f_in,t_in);

    for(int ievent=0;ievent<t_in->GetEntries();ievent++){

      if (ievent % 1000 == 0) std::cout << "  " << ievent << " / " << t_in->GetEntries() << "\r" << std::flush;
      t_in->GetEntry(ievent);

      if(generators.at(i_f) == "Untunedv3.0.6") gen_weight = 1.0;

      double weight = flux_weight*gen_weight*scale*1e38*40;

      if(is_signal_t){
        for(const std::string& var : vars){
          if(vars_t->find(var) == vars_t->end()) throw std::invalid_argument("Variable " + var + " missing from true var map");
          const hist::MultiChannelHistogramManager& mchm = mchm_m.at(var);
          const double val = mchm.IsSplit(true) ? mchm.NumericBin(vars_t->at(var),TrueChannel(nprot_t),true) : vars_t->at(var);
          h_m.at(var).at(gen)->Fill(val,weight);
          h_m_2d.at(var).at(gen)->Fill(nu_e,val,weight);
          //std::cout << nu_e << " " << vars_t->at(var) << std::endl;
        }
      }

    }

    f_in->Close();
  }

  for(const std::string& var : vars){
    TFile* f_out = TFile::Open((AnalysisDir()+"/"+var+"/rootfiles/GeneratorXSec.root").c_str(), "RECREATE");
    for(const std::string& gen : generators){
      h_m.at(var).at(gen)->GetYaxis()->SetTitle("d#sigma (10^{-38} cm^{2})");
      f_out->cd();
      h_m.at(var).at(gen)->Write();
      h_m_2d.at(var).at(gen)->Write();
    }
    f_out->Close();
  }

  for(const std::string& var : vars){
    gSystem->Exec(("mkdir -p "+AnalysisDir()+"/"+var+"/Plots/MakeGeneratorXSec").c_str());
    const hist::MultiChannelHistogramManager& mchm = mchm_m.at(var);

    // One set of plots for each truth channel
    for(const std::string& ch : mchm.Channels(true)){
      const std::string sfx = pfs::ChannelSuffix(ch);

      std::vector<TH1D*> h_v;
      std::vector<std::string> legs = generators;
      std::vector<int> cols;
      int ctr = 0;
      for(const std::string& gen : generators){
        h_v.push_back(mchm.GetChannel(h_m.at(var).at(gen),ch,true));
        cols.push_back(styles.at(ctr+1));
        ctr++;
      }

      TH1D* h_asimov = nullptr;
      if(load_asimov){
        TFile* f_in_hist = TFile::Open((AnalysisDir()+"/"+var+"/rootfiles/Histograms.root").c_str());
        const double POT = ((TH1D*)f_in_hist->Get("Meta/POT"))->GetBinContent(1);
        h_asimov = (TH1D*)f_in_hist->Get("Truth/CV/h_Signal");
        h_asimov->SetDirectory(0);
        CrossSectionH(h_asimov,POT);
        mchm.Restore(h_asimov,ch,true);
        f_in_hist->Close();
      }
      if(h_asimov != nullptr){
        h_v.push_back(h_asimov);
        legs.push_back("MicroBooNE");
        cols.push_back(kBlack);
      }
      pfs::DrawUnstacked(h_v,cols,legs,draw_o,draw_u,false,dbbw,AnalysisDir()+"/"+var+"/Plots/MakeGeneratorXSec/GeneratorXSec"+sfx+".png");

      // Draw the ratio of each generator to the asimov if loaded
      if(load_asimov){
        TH1D* h_asimov = h_v.back();
        std::vector<TH1D*> h_ratios;
        for(TH1D* h : h_v){ 
          std::string name = h->GetName();
          h_ratios.push_back((TH1D*)h->Clone((name+"_Ratio").c_str()));
          h_ratios.back()->Divide(h_asimov);
          std::cout << name << " " << h_ratios.back()->GetBinContent(1) << std::endl;
        }
        pfs::DrawUnstacked(h_ratios,cols,legs,draw_o,draw_u,false,false,AnalysisDir()+"/"+var+"/Plots/MakeGeneratorXSec/GeneratorXSecRatios"+sfx+".png");
      }

      // Shape comparison: normalise each histogram to unit area
      std::vector<TH1D*> h_shape_v;
      for(TH1D* h : h_v){
        TH1D* h_norm = (TH1D*)h->Clone((std::string(h->GetName())+"_shape").c_str());
        h_norm->SetDirectory(0);
        const double integral = h_norm->Integral();
        if(integral > 0) h_norm->Scale(1.0/integral);
        h_norm->GetYaxis()->SetTitle("Normalised");
        h_shape_v.push_back(h_norm);
      }
      pfs::DrawUnstacked(h_shape_v, cols, legs,draw_o,draw_u,false,dbbw,AnalysisDir()+"/"+var+"/Plots/MakeGeneratorXSec/GeneratorXSec_Shape"+sfx+".png");
      for(TH1D* h : h_shape_v) delete h;

    }
  }

}
