#include "Funcs.h"
#include "BranchList.h"
#include "EnergyEstimatorFuncs.h"
#include "Systematics.h"
#include "PlotFuncs.h"
#include "MultiChannelHistograms.h"
#include "WeightFuncs.h"

using namespace syst;

// Try forward folding the CV truth through the special response
// calulated in the CV and special universes, calculate chi2
// between the CV and each special prediction

// mode: proton multiplicity split, Inclusive, TrueNP or TrueRecoNP (see Funcs.h),
// empty uses $DIS_NP_MODE or Inclusive. Selects the channels and the Analysis directory.
// The chi2 is calculated across every channel at once (with the full covariance),
// the plots are drawn separately for each reco channel.
void CVTruthSpecRes(std::string var_list="",std::string mode=""){

  if(mode != "") SetNPMode(mode);
  std::cout << "CVTruthSpecRes: mode " << NPMode() << ", reading from " << AnalysisDir() << std::endl;

  TLegend* l = new TLegend(0.75,0.75,0.98,0.98);
  TCanvas* c = new TCanvas("c","c");

  bool add_detvars = true;
  const bool include_data_stat = true;
  const bool draw_u = true;
  const bool draw_o = true;
  const bool dbbw = true;
  const bool draw_chi2_curve = true;
  const bool diag_only = false;
  const bool draw_cov = false;
  const bool add_nuwro_fd = true;

  //std::vector<std::string> vars = {"Enu","MuonMom","MuonCosTheta","LeadProtonKE","ProtonKE","LeadPionE"};

  std::vector<std::string> vars = var_names;
  // Override the variable list from the command line, e.g. root 'Macro.C("MuonMom,W")'
  if(var_list != "") vars = SplitString(var_list);
  std::vector<std::string> channels_t = TrueChannels();
  std::vector<std::string> channels_r = RecoChannels();

  weight::SetWeightFuncs();
  std::vector<std::string> special_univs;
  for(const auto &item : weight::r_m)
    special_univs.push_back(item.first);
  if(add_nuwro_fd) special_univs.push_back("NuWro");

  for(size_t i_f=0;i_f<vars.size();i_f++){

    std::string label = vars.at(i_f);
    std::cout << label << std::endl;

    // Skip variables whose histograms haven't been generated
    const std::string rootfiles = AnalysisDir()+"/"+label+"/rootfiles/";
    std::vector<std::string> required = {rootfiles+"Histograms.root"};
    if(add_detvars) required.push_back(rootfiles+"Detvars.root");
    if(!FilesExist(required,label)) continue;

    std::string plot_dir = AnalysisDir()+"/"+label+"/Plots/FFTest_CVTruthSpecRes/";
    gSystem->Exec(("mkdir -p "+plot_dir).c_str());

    TFile* f_in = TFile::Open((rootfiles+"Histograms.root").c_str());
    TFile* f_in_detvar = add_detvars ? TFile::Open((rootfiles+"Detvars.root").c_str()) : nullptr;

    // Load binning templates
    hist::MultiChannelHistogramManager mchm(label,true);
    mchm.SetTrueChannelList(channels_t);
    mchm.SetRecoChannelList(channels_r);
    mchm.LoadTemplates();

    std::vector<TH1D*> h_v;
    std::vector<int> fill_colors;
    std::vector<std::string> legs;

    TH1D* h_CV_Truth = (TH1D*)f_in->Get("Truth/CV/h_Signal");
    TH1D* h_CV_Reco = (TH1D*)f_in->Get("Reco/CV/h_Tot");
    TH2D* h_CV_Res = (TH2D*)f_in->Get("Response/CV/h_Signal");

    // Get the CV background prediction
    TH1D* h_CV_Reco_AllBG = (TH1D*)f_in->Get("Reco/CV/h_AllBG");

    for(int i_c=0;i_c<kData;i_c++){
      h_v.push_back((TH1D*)f_in->Get(("Reco/CV/h_"+categories.at(i_c)).c_str()));
      fill_colors.push_back(cat_colors[i_c]);
      legs.push_back(categories.at(i_c));
      //mchm.Restore(h_v.back());
    }

    // Calculate the covariance encoding systemaics in the CV prediction
    // Build this by adding the total background to the FF signal in each universe
    TH2D* h_Cov = (TH2D*)f_in->Get("Reco/Cov/Total/Cov_Tot");   
    h_Cov->Reset();
    for(int i_s=0;i_s<kSystMAX;i_s++){
      if(i_s == kFlux) continue;
      std::vector<TH1D*> h;
      for(int i_u=0;i_u<sys_nuniv.at(i_s);i_u++){
        std::string name = "h_Signal_FF_"+sys_str.at(i_s)+"_"+std::to_string(i_u);
        h.push_back(Multiply(h_CV_Truth,(TH2D*)f_in->Get(("Response/Vars/"+sys_str.at(i_s)+"/h_Signal_"+std::to_string(i_u)).c_str()),name.c_str()));
        ForceAddTH1D(h.back(),(TH1D*)f_in->Get(("Reco/Vars/"+sys_str.at(i_s)+"/h_AllBG_"+std::to_string(i_u)).c_str()));
      }
      TH2D *c,*fc; 
      CalcCovMultisim(sys_str.at(i_s),h,c,fc); 
      h_Cov->Add(c);
      for(TH1D* hh : h) delete hh;
      h.clear();
      delete c;
      delete fc;
   }

   // Do the same with the unisims
   for(int i_s=0;i_s<kUnisimMAX;i_s++){
      std::string name = "h_Signal_FF_"+unisims_str.at(i_s);
      TH1D* h = Multiply(h_CV_Truth,(TH2D*)f_in->Get(("Response/Vars/"+unisims_str.at(i_s)+"/h_Signal").c_str()),name.c_str());
      ForceAddTH1D(h,(TH1D*)f_in->Get(("Reco/Vars/"+unisims_str.at(i_s)+"/h_AllBG").c_str()));
      TH2D *c,*fc; 
      CalcCovUnisim(unisims_str.at(i_s),h_CV_Reco,h,c,fc); 
      h_Cov->Add(c);
      delete h;
      delete c;
      delete fc;
   }

    // Need to be a bit careful with detvars - calculate fractional covariance 
    // in prediction using only detvar info, then scale this to the normal sample
    if(add_detvars){

      TH1D* h_CV_Truth_Detvar = (TH1D*)f_in_detvar->Get("Truth/CV/h_Signal");
      TH1D* h_CV_Reco_Detvar = (TH1D*)f_in_detvar->Get("Reco/CV/h_Tot");
      TH1D* h_CV_tmp = (TH1D*)f_in->Get("Reco/CV/h_Tot")->Clone("h_CV_tmp");

      for(int i_s=0;i_s<kDetvarMAX;i_s++){
        std::string name = "h_Signal_FF_"+detvar_str.at(i_s);
        TH1D* h = Multiply(h_CV_Truth_Detvar,(TH2D*)f_in_detvar->Get(("Response/Vars/"+detvar_str.at(i_s)+"/h_Signal").c_str()),name.c_str());
        ForceAddTH1D(h,(TH1D*)f_in_detvar->Get(("Reco/Vars/"+detvar_str.at(i_s)+"/h_AllBG").c_str()));
        TH2D *c,*fc; 
        CalcCovUnisim(detvar_str.at(i_s),h_CV_Reco_Detvar,h,c,fc); 
        for(int i=0;i<h_CV_Reco_Detvar->GetNbinsX()+2;i++){
          for(int j=0;j<h_CV_Reco_Detvar->GetNbinsX()+2;j++){
            c->SetBinContent(i,j,fc->GetBinContent(i,j)*h_CV_tmp->GetBinContent(i)*h_CV_tmp->GetBinContent(j));
          }
        }
        h_Cov->Add(c);
        delete h;
        delete c; 
        delete fc;
      }

    }
    
    // Add the covariance from the flux
    TH2D* h_Cov_Flux = (TH2D*)f_in->Get("Reco/Cov/Flux/Cov_Tot");
    h_Cov->Add(h_Cov_Flux);

    // Add the MC stat error on the BG to the covariance matrix 
    h_Cov->Add((TH2D*)f_in->Get("Reco/Cov/MCStat/Cov_AllBG"));

    // If requested, also add the estimated stat error on the data
    if(include_data_stat) h_Cov->Add((TH2D*)f_in->Get("Reco/Cov/EstDataStat/Cov_Tot"));

    // Largest chi2 produced by each weight generator, used to pick out the worst ones
    std::vector<std::pair<double,std::string>> gen_max_chi2;

    // chi2 of the NuWro fake data universe(s): (universe, chi2, ndof)
    std::vector<std::tuple<std::string,double,int>> nuwro_chi2;

    for(std::string s : special_univs){

      //std::cout << s << std::endl;
      std::vector<std::pair<double,int>> spec_chi2;

      for(int i=0;i<100;i++){

        std::string spec = s + "_" + std::to_string(i); 

        // Check if the dir exists, end the loop if it doesn't
        TDirectory* d = f_in->GetDirectory(("Truth/Special/"+spec).c_str());
        if(d == nullptr) break;

        std::cout << spec << std::endl;

        TH2D* h_Res_Spec = (TH2D*)f_in->Get(("Response/Special/"+spec+"/h_Signal").c_str());
        TH1D* h_CVT_SpecRes = Multiply(h_CV_Truth,h_Res_Spec,"h_CVT_SpecRes");
        ForceAddTH1D(h_CVT_SpecRes,h_CV_Reco_AllBG);

        // Stat error in the difference between the FF signal in the CV universe and 
        // the FF signal in the alternative universe
        TH2D* h_Stat_Cov = (TH2D*)f_in->Get(("Reco/Special/"+spec+"/SpecialStatCov/Cov_SpecialStat").c_str());
        h_Stat_Cov->Add(h_Cov);
 
        for(int i=0;i<h_CV_Reco->GetNbinsX()+2;i++){
          h_CVT_SpecRes->SetBinError(i,1e-10);
          h_CV_Reco->SetBinError(i,sqrt(h_Stat_Cov->GetBinContent(i,i)));
        }

        std::pair<double,int> chi2 = Chi2(h_CV_Reco,h_CVT_SpecRes,h_Stat_Cov,draw_o,draw_u);
        spec_chi2.push_back(chi2);
        if(s == "NuWro") nuwro_chi2.push_back(std::make_tuple(spec,chi2.first,chi2.second));
        std::cout << "chi2 = " << chi2.first << " ndof = " << chi2.second << " chi2/ndof = " << chi2.first/chi2.second << std::endl;

        // Restore the binning of each reco channel and draw it. Restore returns a new
        // histogram, so the originals keep the numeric binning for the next universe.
        // The chi2 printed on each plot is the combined chi2 over all channels.
        gSystem->Exec(("mkdir -p "+plot_dir+"/"+s).c_str());
        for(std::string ch : channels_r){
          const std::string sfx = ch == "All" ? "" : "_"+ch;
          std::vector<TH1D*> h_v_ch = h_v;
          for(TH1D*& h : h_v_ch) mchm.Restore(h,ch);
          TH1D* h_CV_Reco_ch = h_CV_Reco;
          mchm.Restore(h_CV_Reco_ch,ch);
          TH1D* h_CVT_SpecRes_ch = h_CVT_SpecRes;
          mchm.Restore(h_CVT_SpecRes_ch,ch);
          //pfs::DrawStacked(h_v_ch,fill_colors,legs,h_CV_Reco_ch,h_CVT_SpecRes_ch,draw_o,draw_u,dbbw,plot_dir+"/"+s+"/"+spec+"_CVTimesSpecRes"+sfx+".png",chi2); 
          pfs::DrawStackedRatio(h_v_ch,fill_colors,legs,h_CV_Reco_ch,h_CVT_SpecRes_ch,draw_o,draw_u,dbbw,plot_dir+"/"+s+"/"+spec+"_CVTimesSpecRes"+sfx+".png",chi2); 
          for(TH1D* h : h_v_ch) delete h;
          delete h_CV_Reco_ch;
          delete h_CVT_SpecRes_ch;
        }

        delete h_CVT_SpecRes;

      }

      if(s != "NuWro" && spec_chi2.size()){
        double max_chi2 = 0.0;
        for(const auto &c2 : spec_chi2) max_chi2 = std::max(max_chi2,c2.first);
        gen_max_chi2.push_back(std::make_pair(max_chi2,s));
      }

      if(draw_chi2_curve && spec_chi2.size()){

        TH1D* h_chi2 = new TH1D("h_chi2",";Universe;#chi^{2}/ndof",spec_chi2.size(),0.5,spec_chi2.size()+0.5);
        std::map<std::string,std::pair<double,int>>::iterator it;
        for(size_t i=0;i<spec_chi2.size();i++)
          h_chi2->SetBinContent(i+1,spec_chi2.at(i).first/spec_chi2.at(i).second);

        h_chi2->Draw("HIST");
        h_chi2->SetStats(0);
        c->Print((plot_dir+s+"_chi2.png").c_str());   
        c->Clear();
        
        delete h_chi2;

      }
      
    }

    // Move the plots for the five weight generators with the largest chi2 into a separate folder
    std::sort(gen_max_chi2.rbegin(),gen_max_chi2.rend());
    const std::string top_dir = plot_dir+"Top5/";
    gSystem->Exec(("rm -rf "+top_dir+" && mkdir -p "+top_dir).c_str());
    std::ofstream f_top(top_dir+"Ranking.txt");
    for(size_t i=0;i<gen_max_chi2.size() && i<5;i++){
      const std::string gen = gen_max_chi2.at(i).second;
      const std::string dest = top_dir+std::to_string(i+1)+"_"+gen;
      std::cout << "Top " << i+1 << ": " << gen << " max chi2 = " << gen_max_chi2.at(i).first << std::endl;
      f_top << i+1 << " " << gen << " " << gen_max_chi2.at(i).first << std::endl;
      gSystem->Exec(("mv "+plot_dir+gen+" "+dest).c_str());
      if(draw_chi2_curve) gSystem->Exec(("mv "+plot_dir+gen+"_chi2.png "+dest+"/").c_str());
    }
    f_top.close();

    // Move the results of the remaining weight generators into their own folder
    const std::string others_dir = plot_dir+"Others/";
    gSystem->Exec(("rm -rf "+others_dir+" && mkdir -p "+others_dir).c_str());
    for(size_t i=5;i<gen_max_chi2.size();i++){
      const std::string gen = gen_max_chi2.at(i).second;
      gSystem->Exec(("mv "+plot_dir+gen+" "+others_dir).c_str());
      if(draw_chi2_curve) gSystem->Exec(("mv "+plot_dir+gen+"_chi2.png "+others_dir).c_str());
    }

    // Save this variable's NuWro FD chi2, one line per NuWro universe:
    // <universe> <chi2> <ndof>
    if(add_nuwro_fd){
      std::ofstream f_nuwro(plot_dir+"NuWro_chi2.txt");
      for(const auto& x : nuwro_chi2) f_nuwro << std::get<0>(x) << " " << std::get<1>(x) << " " << std::get<2>(x) << std::endl;
      f_nuwro.close();
    }

    f_in->Close();

  }

  // Table of the NuWro FD chi2 for every variable tested. Built from the per-variable
  // files rather than this job's results, so variables processed by other (parallel)
  // jobs are included too
  if(add_nuwro_fd){
    const std::string table_file = AnalysisDir()+"/FFTest_CVTruthSpecRes_NuWroChi2.txt";
    std::ofstream f_table(table_file);
    f_table << Form("%-28s %-12s %12s %6s %12s %12s","Variable","Universe","chi2","ndof","chi2/ndof","p-value") << std::endl;
    std::vector<std::string> table_vars = var_names;
    for(const std::string& var : vars) if(!in_vec(table_vars,var)) table_vars.push_back(var);
    if(!in_vec(table_vars,std::string("Enu"))) table_vars.push_back("Enu");
    for(const std::string& var : table_vars){
      std::ifstream f_var(AnalysisDir()+"/"+var+"/Plots/FFTest_CVTruthSpecRes/NuWro_chi2.txt");
      if(!f_var.is_open()) continue;
      std::string univ;
      double chi2;
      int ndof;
      while(f_var >> univ >> chi2 >> ndof)
        f_table << Form("%-28s %-12s %12.3f %6d %12.3f %12.4g",var.c_str(),univ.c_str(),chi2,ndof,ndof > 0 ? chi2/ndof : 0.0,TMath::Prob(chi2,ndof)) << std::endl;
    }
    f_table.close();
    std::cout << "Wrote NuWro FD chi2 table to " << table_file << std::endl;
  }

}

