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

void UnderstandingFlux(std::string var_list=""){

  std::vector<std::string> vars = {"MuonMom"};
  // Override the variable list from the command line, e.g. root 'Macro.C("MuonMom,W")'
  if(var_list != "") vars = SplitString(var_list);
  std::vector<std::string> generators = {"Untunedv3.0.6"};
  bool add_detvars = false;
  bool draw_o = false;
  bool draw_u = false;

  int univ = 5;
  std::vector<int> cols;
  std::vector<std::string> legs;
  for(int i_u=0;i_u<univ;i_u++){
    cols.push_back(i_u+1);
    legs.push_back("");
  }

  for(const std::string& var : vars){
    std::cout << var << std::endl;

    // Skip variables whose folding ingredients haven't been generated (run MakeFoldingIngredients.C)
    if(!FilesExist({AnalysisDir()+"/"+var+"/rootfiles/FFGenerators.root"},var)) continue;

    std::string plot_dir = AnalysisDir()+"/"+var+"/Plots/UnderstandingFlux/";
    gSystem->Exec(("mkdir -p " + plot_dir).c_str());

    TFile* f_in = TFile::Open((AnalysisDir()+"/"+var+"/rootfiles/FFGenerators.root").c_str());

    for(std::string gen : generators){

      // Draw the FF generator prediction in every flux universe
      std::vector<TH1D*> h_gen;
      for(int i_u=0;i_u<univ;i_u++) h_gen.push_back((TH1D*)f_in->Get(("Vars/Flux/"+gen+"/Pred_"+std::to_string(i_u)).c_str()));
      pfs::DrawUnstacked(h_gen,cols,legs,draw_o,draw_u,false,false,plot_dir+"Gen_"+gen+".png");
      TH2D *c_gen,*fc_gen;
      CalcCovMultisim(gen+"_Gen",h_gen,c_gen,fc_gen);
      pfs::Draw2DHist(c_gen,plot_dir+"Cov_"+gen+"_Gen.png");

      // Draw the data in each flux universe
      std::vector<TH1D*> h_bgs_data;
      for(int i_u=0;i_u<univ;i_u++) h_bgs_data.push_back((TH1D*)f_in->Get(("Vars/Flux/BGSData/BGSData_"+std::to_string(i_u)).c_str()));
      pfs::DrawUnstacked(h_bgs_data,cols,legs,draw_o,draw_u,false,false,plot_dir+"BGSData_"+gen+".png");
      TH2D *c_bgs_data,*fc_bgs_data;
      CalcCovMultisim(gen+"_BGSData",h_bgs_data,c_bgs_data,fc_bgs_data);
      pfs::Draw2DHist(c_bgs_data,plot_dir+"Cov_"+gen+"_BGSData.png");

      // Draw the difference between the data and pred
      std::vector<TH1D*> h_diff;
      for(int i_u=0;i_u<univ;i_u++){
        h_diff.push_back((TH1D*)h_bgs_data.at(i_u)->Clone(Form("h_diff_%i",i_u)));
        h_diff.back()->Add(h_gen.at(i_u),-1);
      } 
      pfs::DrawUnstacked(h_diff,cols,legs,draw_o,draw_u,false,false,plot_dir+"Diff_"+gen+".png");
      TH2D *c_diff,*fc_diff;
      CalcCovMultisim(gen+"_Diff",h_diff,c_diff,fc_diff);
      pfs::Draw2DHist(c_diff,plot_dir+"Cov_"+gen+"_Diff.png");

      c_gen->Add(c_bgs_data);
      pfs::Draw2DHist(c_gen,plot_dir+"Cov_"+gen+"_Comb.png");

    }

    f_in->Close();

  }

}
