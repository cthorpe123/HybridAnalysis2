#include "Funcs.h"
#include "BranchList.h"
#include "EnergyEstimatorFuncs.h"
#include "Systematics.h"
#include "PlotFuncs.h"
#include "MultiChannelHistograms.h"
#include "WeightFuncs.h"

using namespace syst;

// Calculate the reconstructed event distribution using each variable,
// Add all uncertainties except for the flux, draw each flux universe as
// if it was data and calculate the chi2 this makes with the CV

void FluxChi2(){

  TLegend* l = new TLegend(0.75,0.75,0.98,0.98);
  TCanvas* c = new TCanvas("c","c");

  bool add_detvars = true;
  const bool include_data_stat = true;
  const bool draw_u = false;
  const bool draw_o = false;
  const bool dbbw = true;
  const bool draw_chi2_curve = true;
  const bool draw_cov = false;
  const bool debug_flux = true;   // draw the first n_debug_flux flux universes with the CV
  const bool diag_only = false;
  const int n_debug_flux = 5;

  std::vector<std::string> vars = var_names;
  std::vector<std::string> channels_t = {"All"};
  std::vector<std::string> channels_r = {"All"};

  for(size_t i_f=0;i_f<vars.size();i_f++){

    std::string label = vars.at(i_f);
    std::cout << label << std::endl;
    if(label != "Enu") continue;

    std::string plot_dir = AnalysisDir()+"/"+label+"/Plots/FluxChi2/";
    gSystem->Exec(("mkdir -p "+plot_dir).c_str());

    TFile* f_in = TFile::Open((AnalysisDir()+"/"+label+"/rootfiles/Histograms.root").c_str());
    TFile* f_in_detvar = add_detvars ? TFile::Open((AnalysisDir()+"/"+label+"/rootfiles/Detvars.root").c_str()) : nullptr;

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

    // If requested, also add the estimated stat error on the data
    if(include_data_stat) h_Cov->Add((TH2D*)f_in->Get("Reco/Cov/EstDataStat/Cov_Tot"));

    // When folding the special universe through the CV response, we assume the 
    // usual MC stat eƒrror from the CV
    TH2D* h_Cov_MCStat = (TH2D*)f_in->Get("Reco/Cov/MCStat/Cov_Tot");
    h_Cov->Add(h_Cov_MCStat);

    // Treat each flux universe as fake data and calculate its chi2 with the CV
    std::vector<double> chi2_flux;
    std::vector<int> ndof_flux;
    int ndof = 0;
    for(int i_u=0;i_u<sys_nuniv.at(kFlux);i_u++){
      TH1D* h_Flux_Reco = (TH1D*)f_in->Get(("Reco/Vars/"+sys_str.at(kFlux)+"/h_Tot_"+std::to_string(i_u)).c_str());
      std::pair<double,int> chi2 = Chi2(h_CV_Reco,h_Flux_Reco,h_Cov,draw_o,draw_u,diag_only);
      chi2_flux.push_back(chi2.first);
      ndof_flux.push_back(chi2.second);
      ndof = chi2.second;
      //std::cout << label << " flux universe " << i_u << " chi2/ndof = " << chi2.first << "/" << chi2.second << std::endl;
    }

    // Save the chi2 of every flux universe in a TTree, one file per variable
    {
      const std::string tree_file = AnalysisDir()+"/"+label+"/rootfiles/FluxChi2.root";
      TDirectory* dir_before = gDirectory;
      TFile* f_out = new TFile(tree_file.c_str(),"RECREATE");
      TTree* t_out = new TTree("FluxChi2",("chi2 between each flux universe and the CV, "+label).c_str());
      int univ, t_ndof;
      double t_chi2, chi2_ndof, p_value;
      t_out->Branch("univ",&univ);
      t_out->Branch("chi2",&t_chi2);
      t_out->Branch("ndof",&t_ndof);
      t_out->Branch("chi2_ndof",&chi2_ndof);
      t_out->Branch("p_value",&p_value);
      for(size_t i_u=0;i_u<chi2_flux.size();i_u++){
        univ = i_u;
        t_chi2 = chi2_flux.at(i_u);
        t_ndof = ndof_flux.at(i_u);
        chi2_ndof = t_ndof > 0 ? t_chi2/t_ndof : 0.0;
        p_value = TMath::Prob(t_chi2,t_ndof);
        t_out->Fill();
      }
      t_out->Write();
      f_out->Close();
      delete f_out;
      dir_before->cd();
      std::cout << "Wrote " << chi2_flux.size() << " universes to " << tree_file << std::endl;
    }

    // Debug: draw the first n_debug_flux flux universes alongside the CV they're compared
    // to above, with each universe's chi2/ndof in the legend
    if(debug_flux){

      std::vector<TH1D*> h_flux;
      std::vector<int> flux_colors;
      std::vector<std::string> flux_legs;
      for(int i_u=0;i_u<std::min(n_debug_flux,(int)chi2_flux.size());i_u++){
        TH1D* h = (TH1D*)f_in->Get(("Reco/Vars/"+sys_str.at(kFlux)+"/h_Tot_"+std::to_string(i_u)).c_str());
        h_flux.push_back((TH1D*)h->Clone(("h_debug_flux_"+label+"_"+std::to_string(i_u)).c_str()));
        flux_colors.push_back(gStyle->GetColorPalette(i_u*254/std::max(1,n_debug_flux-1)));
        flux_legs.push_back(Form("Univ %d (%.0f/%d)",i_u,chi2_flux.at(i_u),ndof));
      }
      // CV goes last so it's drawn on top of the universes
      h_flux.push_back((TH1D*)h_CV_Reco->Clone(("h_debug_flux_cv_"+label).c_str()));
      flux_colors.push_back(kBlack);
      flux_legs.push_back("CV");
      // Restore replaces the histogram, so loop by reference
      for(TH1D*& h : h_flux){
        h->SetDirectory(0);
        mchm.Restore(h);
      }

      pfs::DrawUnstacked(h_flux,flux_colors,flux_legs,draw_o,draw_u,false,dbbw,plot_dir+"Debug_FluxUniv.png");

      for(TH1D* h : h_flux) delete h;

    }

    // Histogram the chi2/ndof values across the flux universes
    double chi2_max = *std::max_element(chi2_flux.begin(),chi2_flux.end());
    TH1D* h_chi2 = new TH1D(("h_chi2_"+label).c_str(),";#chi^{2}/ndof;Universes",40,0.0,3.0);
    for(double chi2 : chi2_flux) h_chi2->Fill(chi2/ndof);
    pfs::DrawUnstacked({h_chi2},{1},{label},false,false,false,false,plot_dir+"Chi2.png");
    delete h_chi2;

    f_in->Close();

  }

}

