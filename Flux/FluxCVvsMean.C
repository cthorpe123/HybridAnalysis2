#include "TTree.h"
#include "TLeafF16.h"
#pragma link C++ class TLeafF16+;
#include "Funcs.h"
#include "BranchList.h"
#include "Systematics.h"
#include "PlotFuncs.h"

using namespace syst;

// Build the true neutrino energy distribution in the CV and the mean of the flux
// universes, for each neutrino flavour and for the signal, using the same weights as
// the analysis histograms (Histograms2.h): CV = weightSplineTimesTune, universe i =
// weightSplineTimesTune*weightsFlux[i]/1000. If the universes were centred on the CV,
// mean/CV would be flat at 1.
//
// Also counts universe weights stuck at the limits of the unsigned short they're
// stored in (0 or 65535, i.e. weight 0 or >= 65.535).
//
// Usage (from the Flux directory):
//   root -l -b -q FluxCVvsMean.C             all CV overlays
//   root -l -b -q 'FluxCVvsMean.C(100000)'   first 100k entries of each
//
// Output: FluxCVvsMean.root, plots in Plots/FluxCVvsMean/

void FluxCVvsMean(Long64_t max_events=-1){

  gROOT->SetBatch(true);

  const int nbins = 120;
  const double e_min = 0.0, e_max = 3.0;
  const bool use_genie_weight = true; // false: flux weights only, as in MakeFluxRatios.C

  std::string in_dir = "/exp/uboone/data/users/cthorpe/DIS/Lanpandircell/retupled/";
  std::vector<std::string> files_v = {
    "run1/Filtered_Merged_checkout_MCC9.10_Run123_v10_04_07_20_BNB_nu_overlay_surprise_reco2_hist_1.root",
    "run3/Filtered_Merged_checkout_MCC9.10_Run123_v10_04_07_20_BNB_nu_overlay_surprise_reco2_hist_3.root",
    "run4b/Filtered_Merged_checkout_MCC9.10_Run4b_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist.root",
    "run4c/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist_4c.root",
    "run4d/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist_4d.root",
    "run5/Filtered_Merged_checkout_MCC9.10_Run4acd5_v10_04_07_20_BNB_nu_overlay_retuple_retuple_hist_5.root"
  };

  // Samples: each flavour, plus the analysis signal
  const std::vector<std::string> samples = {"NuMu","NuMuBar","NuE","NuEBar","Signal"};
  const std::vector<std::string> sample_titles = {"#nu_{#mu}","#bar{#nu}_{#mu}","#nu_{e}","#bar{#nu}_{e}","Signal"};
  auto in_sample = [](int i_s){
    switch(i_s){
      case 0: return nu_pdg == 14;
      case 1: return nu_pdg == -14;
      case 2: return nu_pdg == 12;
      case 3: return nu_pdg == -12;
      case 4: return (bool)is_signal_t;
    }
    return false;
  };

  const int nu = sys_nuniv.at(kFlux);
  TH1::AddDirectory(false);
  std::vector<TH1D*> h_cv(samples.size());
  std::vector<std::vector<TH1D*>> h_univ(samples.size(),std::vector<TH1D*>(nu));
  for(size_t i_s=0;i_s<samples.size();i_s++){
    const std::string title = sample_titles.at(i_s)+";True Neutrino Energy [GeV];Events";
    h_cv.at(i_s) = new TH1D(("h_"+samples.at(i_s)+"_CV").c_str(),title.c_str(),nbins,e_min,e_max);
    for(int i_u=0;i_u<nu;i_u++)
      h_univ.at(i_s).at(i_u) = new TH1D(("h_"+samples.at(i_s)+"_Univ_"+std::to_string(i_u)).c_str(),title.c_str(),nbins,e_min,e_max);
  }

  Long64_t n_weights = 0, n_zero = 0, n_saturated = 0, n_short = 0;

  for(size_t i_f=0;i_f<files_v.size();i_f++){

    std::string file = in_dir + files_v.at(i_f);
    std::cout << "Processing " << file << std::endl;

    TFile* f_in = nullptr;
    TTree* t_in = nullptr;
    bool is_overlay,load_syst;
    LoadTreeFiltered(file,f_in,t_in,is_overlay,load_syst);
    if(!load_syst){
      std::cout << "No flux weights in " << file << ", skipping" << std::endl;
      f_in->Close();
      continue;
    }

    Long64_t n = t_in->GetEntries();
    if(max_events > 0) n = std::min(n,max_events);
    for(Long64_t ievent=0;ievent<n;ievent++){

      if(ievent % 10000 == 0) std::cout << "  " << ievent << " / " << n << "\r" << std::flush;
      t_in->GetEntry(ievent);

      const double w_cv = use_genie_weight ? weightSplineTimesTune : 1.0;
      if(!std::isfinite(w_cv) || w_cv <= 0) continue;

      if((int)weightsFlux->size() < nu){ n_short++; continue; }
      for(int i_u=0;i_u<nu;i_u++){
        n_weights++;
        if(weightsFlux->at(i_u) == 0) n_zero++;
        if(weightsFlux->at(i_u) == 65535) n_saturated++;
      }

      for(size_t i_s=0;i_s<samples.size();i_s++){
        if(!in_sample(i_s)) continue;
        h_cv.at(i_s)->Fill(nu_e,w_cv);
        for(int i_u=0;i_u<nu;i_u++) h_univ.at(i_s).at(i_u)->Fill(nu_e,w_cv*weightsFlux->at(i_u)/1000.0);
      }

    }
    std::cout << std::endl;

    f_in->Close();

  }

  std::cout << "Universe weights checked: " << n_weights << ", equal to 0: " << n_zero
            << ", saturated at 65.535: " << n_saturated << std::endl;
  if(n_short) std::cout << "Events skipped with fewer than " << nu << " flux weights: " << n_short << std::endl;

  // Mean and RMS of the universes, and their ratio to the CV
  std::vector<TH1D*> h_mean(samples.size()), h_ratio(samples.size()), h_rms_frac(samples.size());
  for(size_t i_s=0;i_s<samples.size();i_s++){
    h_mean.at(i_s) = (TH1D*)h_cv.at(i_s)->Clone(("h_"+samples.at(i_s)+"_Mean").c_str());
    h_rms_frac.at(i_s) = (TH1D*)h_cv.at(i_s)->Clone(("h_"+samples.at(i_s)+"_FracRMS").c_str());
    h_rms_frac.at(i_s)->GetYaxis()->SetTitle("Universe RMS / CV");
    for(int i=0;i<nbins+2;i++){
      double sum = 0, sum2 = 0;
      for(int i_u=0;i_u<nu;i_u++){
        const double x = h_univ.at(i_s).at(i_u)->GetBinContent(i);
        sum += x;
        sum2 += x*x;
      }
      const double mean = sum/nu, rms = sqrt(std::max(sum2/nu - mean*mean,0.0));
      h_mean.at(i_s)->SetBinContent(i,mean);
      h_mean.at(i_s)->SetBinError(i,rms);
      const double cv = h_cv.at(i_s)->GetBinContent(i);
      h_rms_frac.at(i_s)->SetBinContent(i,cv > 0 ? rms/cv : 0.0);
      h_rms_frac.at(i_s)->SetBinError(i,0.0);
    }
    h_ratio.at(i_s) = (TH1D*)h_mean.at(i_s)->Clone(("h_"+samples.at(i_s)+"_MeanOverCV").c_str());
    for(int i=0;i<nbins+2;i++){
      const double cv = h_cv.at(i_s)->GetBinContent(i);
      h_ratio.at(i_s)->SetBinContent(i,cv > 0 ? h_mean.at(i_s)->GetBinContent(i)/cv : 0.0);
      h_ratio.at(i_s)->SetBinError(i,0.0);
    }
    h_ratio.at(i_s)->GetYaxis()->SetTitle("Universe Mean / CV");
  }

  // Summary table: mean/CV and the universe spread, in coarse energy ranges
  const std::vector<double> edges = {0.0,0.25,0.5,0.75,1.0,1.25,1.5,1.75,2.0,2.5,3.0};
  for(size_t i_s=0;i_s<samples.size();i_s++){
    if(h_cv.at(i_s)->Integral() <= 0) continue;
    std::cout << std::endl << samples.at(i_s) << ": total rate, universe mean / CV = "
              << h_mean.at(i_s)->Integral()/h_cv.at(i_s)->Integral() << std::endl;
    std::cout << Form("  %-12s %12s %12s %12s","E (GeV)","CV events","Mean/CV","RMS/CV") << std::endl;
    for(size_t i_e=0;i_e+1<edges.size();i_e++){
      const int b1 = h_cv.at(i_s)->FindBin(edges.at(i_e)+1e-6), b2 = h_cv.at(i_s)->FindBin(edges.at(i_e+1)-1e-6);
      const double cv = h_cv.at(i_s)->Integral(b1,b2);
      if(cv <= 0) continue;
      double sum = 0, sum2 = 0;
      for(int i_u=0;i_u<nu;i_u++){ const double x = h_univ.at(i_s).at(i_u)->Integral(b1,b2); sum += x; sum2 += x*x; }
      const double mean = sum/nu, rms = sqrt(std::max(sum2/nu - mean*mean,0.0));
      std::cout << Form("  %4.2f - %4.2f  %12.1f %12.3f %12.3f",edges.at(i_e),edges.at(i_e+1),cv,mean/cv,rms/cv) << std::endl;
    }
  }

  // Plots
  const std::string plot_dir = "Plots/FluxCVvsMean/";
  gSystem->mkdir(plot_dir.c_str(),true);
  for(size_t i_s=0;i_s<samples.size();i_s++){
    if(h_cv.at(i_s)->Integral() <= 0) continue;
    pfs::DrawUnstacked({h_mean.at(i_s),h_cv.at(i_s)},{kRed+1,kBlack},{"Universe Mean","CV"},false,false,false,false,plot_dir+samples.at(i_s)+"_Enu.png");
    pfs::DrawUnstacked({h_ratio.at(i_s)},{kRed+1},{"Universe Mean / CV"},false,false,false,false,plot_dir+samples.at(i_s)+"_MeanOverCV.png","Mean/CV");
    pfs::DrawUnstacked({h_rms_frac.at(i_s)},{kBlue+1},{"Universe RMS / CV"},false,false,false,false,plot_dir+samples.at(i_s)+"_FracRMS.png","RMS/CV");
  }

  TFile* f_out = new TFile("FluxCVvsMean.root","RECREATE");
  for(size_t i_s=0;i_s<samples.size();i_s++){
    TDirectory* d = f_out->mkdir(samples.at(i_s).c_str());
    d->cd();
    h_cv.at(i_s)->Write();
    h_mean.at(i_s)->Write();
    h_ratio.at(i_s)->Write();
    h_rms_frac.at(i_s)->Write();
    TDirectory* d_u = d->mkdir("Universes");
    d_u->cd();
    for(TH1D* h : h_univ.at(i_s)) h->Write();
  }
  f_out->Close();
  std::cout << "Wrote FluxCVvsMean.root and plots in " << plot_dir << std::endl;

}
