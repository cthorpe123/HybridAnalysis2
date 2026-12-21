#include "Funcs.h"
#include "BranchList.h"
#include "EnergyEstimatorFuncs.h"
#include "Systematics.h"
#include "PlotFuncs.h"
#include "MultiChannelHistograms.h"
#include "WeightFuncs.h"

using namespace syst;

// Try forward folding the special truth through the CV response

// mode: proton multiplicity split, Inclusive, TrueNP or TrueRecoNP (see Funcs.h),
// empty uses $DIS_NP_MODE or Inclusive. Selects the channels and the Analysis directory.
// The chi2 is calculated across every channel at once (with the full covariance),
// the plots are drawn separately for each reco channel.
void SpecTruthCVRes(std::string var_list="",std::string mode=""){

  if(mode != "") SetNPMode(mode);
  std::cout << "SpecTruthCVRes: mode " << NPMode() << ", reading from " << AnalysisDir() << std::endl;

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

    std::string plot_dir = AnalysisDir()+"/"+label+"/Plots/FFTest_SpecTruthCVRes/";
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
    //for(int i=0;i<h_Cov_Flux->GetNbinsX()+2;i++)
    //  for(int j=0;j<h_Cov_Flux->GetNbinsY()+2;j++)
    //    if(i != j) h_Cov_Flux->SetBinContent(i,j,0.0);
    h_Cov->Add(h_Cov_Flux);

    // Add the MC stat error on the BG to the covariance matrix 
    //h_Cov->Add((TH2D*)f_in->Get("Reco/Cov/MCStat/Cov_AllBG"));

    // If requested, also add the estimated stat error on the data
    if(include_data_stat) h_Cov->Add((TH2D*)f_in->Get("Reco/Cov/EstDataStat/Cov_Tot"));

    // When folding the special universe through the CV response, we assume the 
    // usual MC stat error from the CV
    TH2D* h_Cov_MCStat = (TH2D*)f_in->Get("Reco/Cov/MCStat/Cov_Tot");
    h_Cov->Add(h_Cov_MCStat);

    // Largest chi2 produced by each weight generator, used to pick out the worst ones
    std::vector<std::pair<double,std::string>> gen_max_chi2;

    for(std::string s : special_univs){

      //std::cout << s << std::endl;
      std::vector<std::pair<double,int>> spec_chi2;

      for(int i=0;i<100;i++){
        
        std::string spec = s + "_" + std::to_string(i); 

        // Check if the dir exists, end the loop if it doesn't
        TDirectory* d = f_in->GetDirectory(("Truth/Special/"+spec).c_str());
        if(d == nullptr) break;

        std::cout << spec << std::endl;

        TH1D* h_Spec_Truth = (TH1D*)f_in->Get(("Truth/Special/"+spec+"/h_Signal").c_str());
        TH1D* h_SpecT_CVRes = Multiply(h_Spec_Truth,h_CV_Res,"h_SpecT_CVRes_2");
        ForceAddTH1D(h_SpecT_CVRes,h_CV_Reco_AllBG);

        // When folding the spec through the CV response,
        // assume the usual stat error and assume the data stat error is 
        // equal to sqrt of pred in spec universe 
        TH2D* h_EstData_Cov = (TH2D*)h_Cov->Clone("h_EstData_Cov");
        h_EstData_Cov->Reset();
        for(int i=0;i<h_CV_Reco->GetNbinsX()+2;i++) 
          h_EstData_Cov->SetBinContent(i,i,h_SpecT_CVRes->GetBinContent(i));
        h_EstData_Cov->Add(h_Cov); 

        std::pair<double,int> chi2 = Chi2(h_CV_Reco,h_SpecT_CVRes,h_EstData_Cov,draw_o,draw_u);
        spec_chi2.push_back(chi2);
        std::cout << "chi2 = " << chi2.first << " ndof = " << chi2.second << " chi2/ndof = " << chi2.first/chi2.second << std::endl;

        for(int i=0;i<h_CV_Reco->GetNbinsX()+2;i++){
          h_CV_Reco->SetBinError(i,sqrt(h_EstData_Cov->GetBinContent(i,i)));
          h_SpecT_CVRes->SetBinError(i,1e-10);
        }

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
          TH1D* h_SpecT_CVRes_ch = h_SpecT_CVRes;
          mchm.Restore(h_SpecT_CVRes_ch,ch);
          //pfs::DrawStacked(h_v_ch,fill_colors,legs,h_CV_Reco_ch,h_SpecT_CVRes_ch,draw_o,draw_u,dbbw,plot_dir+"/"+s+"/"+spec+"_SpecTimesCVResStacked"+sfx+".png",chi2); 
          pfs::DrawStackedRatio(h_v_ch,fill_colors,legs,h_CV_Reco_ch,h_SpecT_CVRes_ch,draw_o,draw_u,dbbw,plot_dir+"/"+s+"/"+spec+"_SpecTimesCVResStacked"+sfx+".png",chi2); 
          for(TH1D* h : h_v_ch) delete h;
          delete h_CV_Reco_ch;
          delete h_SpecT_CVRes_ch;
        }

        delete h_SpecT_CVRes;
        delete h_EstData_Cov;
        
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
        c->Print((plot_dir+s+"_chi2_2.png").c_str());   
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
      if(draw_chi2_curve) gSystem->Exec(("mv "+plot_dir+gen+"_chi2_2.png "+dest+"/").c_str());
    }
    f_top.close();

    // Move the results of the remaining weight generators into their own folder
    const std::string others_dir = plot_dir+"Others/";
    gSystem->Exec(("rm -rf "+others_dir+" && mkdir -p "+others_dir).c_str());
    for(size_t i=5;i<gen_max_chi2.size();i++){
      const std::string gen = gen_max_chi2.at(i).second;
      gSystem->Exec(("mv "+plot_dir+gen+" "+others_dir).c_str());
      if(draw_chi2_curve) gSystem->Exec(("mv "+plot_dir+gen+"_chi2_2.png "+others_dir).c_str());
    }

    f_in->Close();

  }

}

