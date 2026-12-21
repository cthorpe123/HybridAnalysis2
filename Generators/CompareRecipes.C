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

// Chi2 across every reco channel at once, using the full covariance. Copies the bins being
// used into histograms without any gaps first, as the under/overflow bins of the different
// channels are spread throughout the numeric binning scheme when split by reco protons.

std::pair<double,int> ChannelChi2(const hist::MultiChannelHistogramManager& mchm,const TH1D* h1,const TH1D* h2,const TH2D* h_cov,bool over,bool under,bool diag_only){
  const std::vector<int> bins = mchm.NumericBins(over,under);
  const int n = bins.size();
  TH1D h1_c("h1_c","",n,0,n), h2_c("h2_c","",n,0,n);
  TH2D h_cov_c("h_cov_c","",n,0,n,n,0,n);
  for(int i=0;i<n;i++){
    h1_c.SetBinContent(i+1,h1->GetBinContent(bins.at(i)));
    h2_c.SetBinContent(i+1,h2->GetBinContent(bins.at(i)));
    for(int j=0;j<n;j++) h_cov_c.SetBinContent(i+1,j+1,h_cov->GetBinContent(bins.at(i),bins.at(j)));
  }
  return Chi2(&h1_c,&h2_c,&h_cov_c,false,false,diag_only);
}

// mode: proton multiplicity split, Inclusive, TrueNP or TrueRecoNP (see Funcs.h),
// empty uses $DIS_NP_MODE or Inclusive. Selects the channels and the Analysis directory.
// The chi2 is calculated across every reco channel at once (with the full covariance),
// the plots are drawn separately for each reco channel.
void CompareRecipes(std::string var_list="",std::string mode=""){

  if(mode != "") SetNPMode(mode);
  std::cout << "CompareRecipes: mode " << NPMode() << ", reading from " << AnalysisDir() << std::endl;

  std::vector<std::string> vars = var_names;
  // Override the variable list from the command line, e.g. root 'Macro.C("MuonMom,W")'
  if(var_list != "") vars = SplitString(var_list);
  
  std::vector<std::string> generators = {"Untunedv3.0.6","v3.0.6","NuWro","GiBUU"};
  std::vector<std::string> recipes = {"Recipe1","Recipe7"};
  std::vector<std::string> recipe_names = {"Full Release","Big Matrix Method"};
  
  std::vector<int> styles = {1,2,3,4,6,7};
  int n_r=recipes.size();
  bool add_detvars = true;
  bool draw_o = false;
  bool draw_u = false;
  bool shape_only = false;
  
  std::vector<std::string> sys_v = {"Total","DataStat","BGMCStat"};
  for(int i_s=0;i_s<kSystMAX;i_s++) sys_v.push_back(sys_str.at(i_s));
  for(int i_s=0;i_s<kUnisimMAX;i_s++) sys_v.push_back(unisims_str.at(i_s));
  if(add_detvars) for(int i_s=0;i_s<kDetvarMAX;i_s++) sys_v.push_back(detvar_str.at(i_s));
  

  for(const std::string& var : vars){
    std::cout << var << std::endl;

    // Skip variables where any of the recipe outputs haven't been generated
    std::vector<std::string> required;
    for(std::string r : recipes)
      required.push_back(AnalysisDir()+"/"+var+"/rootfiles/"+r+(shape_only ? "_ShapeOnly" : "")+".root");
    if(!FilesExist(required,var)) continue;

    std::string plot_dir = !shape_only ? AnalysisDir()+"/"+var+"/Plots/CompareRecipes/" 
                                       : AnalysisDir()+"/"+var+"/Plots/CompareRecipesShape/";
    
    gSystem->Exec(("mkdir -p " + plot_dir).c_str());

    // Binning templates, used to draw each reco channel
    hist::MultiChannelHistogramManager mchm(var,true);
    mchm.SetTrueChannelList(TrueChannels());
    mchm.SetRecoChannelList(RecoChannels());
    mchm.LoadTemplates();

    // Open the files contianing the different recipes 
    std::vector<TFile*> f_in_v;
    for(std::string r : recipes){
      if(!shape_only) f_in_v.push_back(TFile::Open((AnalysisDir()+"/"+var+"/rootfiles/"+r+".root").c_str()));
      else f_in_v.push_back(TFile::Open((AnalysisDir()+"/"+var+"/rootfiles/"+r+"_ShapeOnly.root").c_str()));
    }

    // Big map storing the covariance calculated for each systematic, generator and recipe
    // h_cov_m[sys][gen][rec]
    std::map<std::string,std::vector<std::vector<TH2D*>>> h_cov_m;
    std::map<std::string,std::vector<std::vector<TH1D*>>> h_fe_m;
    for(std::string sys : sys_v){
      h_cov_m[sys] = std::vector<std::vector<TH2D*>>(generators.size(),std::vector<TH2D*>(recipes.size(),nullptr));
      h_fe_m[sys] = std::vector<std::vector<TH1D*>>(generators.size(),std::vector<TH1D*>(recipes.size(),nullptr));
      for(size_t i_g=0;i_g<generators.size();i_g++){
        for(size_t i_r=0;i_r<recipes.size();i_r++){
          h_cov_m[sys].at(i_g).at(i_r) = (TH2D*)f_in_v.at(i_r)->Get((generators.at(i_g)+"/"+"Cov_"+sys).c_str());
          h_fe_m[sys].at(i_g).at(i_r) = (TH1D*)f_in_v.at(i_r)->Get((generators.at(i_g)+"/"+"FE_"+sys).c_str());
          if(sys == "Flux") pfs::Draw2DHist(h_cov_m[sys].at(i_g).at(i_r),plot_dir+"Cov_"+generators.at(i_g)+"_"+recipes.at(i_r)+".png"); 
          //h_fe_m[sys].at(i_g).at(i_r)->SetLineStyle(styles.at(i_r));
        }
      }
    }

    TH1D* h_data = (TH1D*)f_in_v.at(0)->Get((generators.at(0)+"/BGSData").c_str()); 

    std::vector<std::vector<std::pair<double,int>>> chi2_v;
    for(size_t i_g=0;i_g<generators.size();i_g++){
      std::string gen = generators.at(i_g);
      std::string plot_dir_gen = !shape_only ? AnalysisDir()+"/"+var+"/Plots/CompareRecipes/"+gen+"/" 
                                             : AnalysisDir()+"/"+var+"/Plots/CompareRecipesShape/"+gen+"/";
      gSystem->Exec(("mkdir -p " + plot_dir_gen).c_str());

      TH1D* h_pred = (TH1D*)f_in_v.at(0)->Get((gen+"/Pred").c_str()); 

      // Compare the fractional errors by category between methods
      for(std::string sys : sys_v){
        std::vector<TH1D*> fe_v = h_fe_m[sys].at(i_g);
        fe_v.at(0)->GetYaxis()->SetTitle("Frac. Unc.");
        pfs::DrawUnstackedChannels(mchm,false,fe_v,styles,recipe_names,draw_o,draw_u,false,false,plot_dir_gen+"FE_"+sys+".png");
      }

      // Compute the total FE from unisims
      std::vector<TH2D*> h_cov_unisim_v;
      std::vector<TH1D*> h_fe_unisim_v;
      for(size_t i_r=0;i_r<recipes.size();i_r++){
        h_cov_unisim_v.push_back((TH2D*)h_cov_m["Total"].at(i_g).at(i_r)->Clone(("Unisim_"+recipes.at(i_r)).c_str()));
        h_cov_unisim_v.back()->Reset();
        for(std::string u : unisims_str) h_cov_unisim_v.back()->Add(h_cov_m[u].at(i_g).at(i_r));
        h_fe_unisim_v.push_back((TH1D*)h_pred->Clone(("h_fe_unisim_"+recipes.at(i_r)).c_str()));
        MakeFEHist(h_fe_unisim_v.back(),h_pred,h_cov_unisim_v.back()); 
      }
      pfs::DrawUnstackedChannels(mchm,false,h_fe_unisim_v,styles,recipe_names,draw_o,draw_u,false,false,plot_dir_gen+"FE_Unisim.png");

      // Compute the total FE from the detvars
      if(add_detvars){
        std::vector<TH2D*> h_cov_detvar_v;
        std::vector<TH1D*> h_fe_detvar_v;
        for(size_t i_r=0;i_r<recipes.size();i_r++){
          h_cov_detvar_v.push_back((TH2D*)h_cov_m["Total"].at(i_g).at(i_r)->Clone(("Detvar_"+recipes.at(i_r)).c_str()));
          h_cov_detvar_v.back()->Reset();
          for(std::string u : detvar_str) h_cov_detvar_v.back()->Add(h_cov_m[u].at(i_g).at(i_r));
          h_fe_detvar_v.push_back((TH1D*)h_pred->Clone(("h_fe_detvar_"+recipes.at(i_r)).c_str()));
          MakeFEHist(h_fe_detvar_v.back(),h_pred,h_cov_detvar_v.back()); 
        }
        pfs::DrawUnstackedChannels(mchm,false,h_fe_detvar_v,styles,recipe_names,draw_o,draw_u,false,false,plot_dir_gen+"FE_Detvar.png");
      }


      // Calculate the chi2 with the asimov data/beam data using each recipe and compare
      chi2_v.push_back(std::vector<std::pair<double,int>>());
      for(size_t i_r=0;i_r<recipes.size();i_r++){
        
        h_pred = (TH1D*)f_in_v.at(i_r)->Get((gen+"/Pred").c_str()); 
        h_data = (TH1D*)f_in_v.at(i_r)->Get((generators.at(i_g)+"/BGSData").c_str()); 
        const TH2D* h_cov =  h_cov_m["Total"].at(i_g).at(i_r);
        const TH2D* h_cov_data = h_cov_m["DataStat"].at(i_g).at(i_r);
        
        /*
        TH2D* h_cov_pred = (TH2D*)h_cov->Clone("h_cov_pred"); 
        h_cov_pred->Add(h_cov_m["DataStat"].at(i_g).at(i_r),-1);
        */

        std::pair<double,int> chi2 = ChannelChi2(mchm,h_pred,h_data,h_cov,draw_o,draw_u,false);
        chi2_v.back().push_back(chi2);
        std::cout << "Recipe " << i_r+1 << " "  << var << " " << gen << ", chi2/ndof = " << chi2.first << "/" << chi2.second << " = " << chi2.first/chi2.second << std::endl;
        
        std::pair<double,int> chi2_diag = ChannelChi2(mchm,h_pred,h_data,h_cov,draw_o,draw_u,true);
        std::cout << "Recipe " << i_r+1 << " "  << var << " " << gen << ", chi2/ndof = " << chi2_diag.first << "/" << chi2_diag.second << " = " << chi2_diag.first/chi2_diag.second << std::endl;
        
        std::string leg = gen + ", chi2/ndof = " + to_string_with_precision(chi2.first/chi2.second,2);
        pfs::DrawUnstackedChannels(mchm,false,{h_data,h_pred},{1,(int)i_g+2},{"Data",leg},draw_o,draw_u,true,true,plot_dir_gen+"Test_"+recipes.at(i_r)+".png");

      }

    }

    // Draw all generators together with their chi2s
    for(size_t i_r=0;i_r<recipes.size();i_r++){
      std::vector<TH1D*> h_pred_v;
      std::vector<std::string> legs;
      std::vector<int> cols;
      for(size_t i_g=0;i_g<generators.size();i_g++){
        std::string gen =  generators.at(i_g);
        cols.push_back(styles.at(i_g+1));
        h_pred_v.push_back((TH1D*)f_in_v.at(0)->Get((gen+"/Pred").c_str())->Clone(("h_Pred_"+gen).c_str()));
        legs.push_back(gen+" #chi^{2}/n="+to_string_with_precision(chi2_v.at(i_g).at(i_r).first/chi2_v.at(i_g).at(i_r).second,2));
        const TH2D* h_cov =  h_cov_m["Total"].at(i_g).at(i_r);
        //for(int i_b=0;i_b<h_pred_v.back()->GetNbinsX()+2;i_b++) h_pred_v.back()->SetBinError(i_b,sqrt(h_cov->GetBinContent(i_b,i_b)));
      }

      h_pred_v.push_back((TH1D*)f_in_v.at(i_r)->Get((generators.at(0)+"/BGSData").c_str())->Clone("h_data"));
      //for(int i_b=0;i_b<h_pred_v.back()->GetNbinsX()+2;i_b++) h_pred_v.back()->SetBinError(i_b,0);
      cols.push_back(1);
      legs.push_back("Asimov Data");

      pfs::DrawUnstackedChannels(mchm,false,h_pred_v,cols,legs,draw_o,draw_u,true,true,plot_dir+"Test_"+recipes.at(i_r)+".png");

      for(TH1D* hh : h_pred_v) delete hh;
    }

    for(TFile* f : f_in_v) f->Close();

  }

}
