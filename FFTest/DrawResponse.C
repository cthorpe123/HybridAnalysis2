#include "Funcs.h"
#include "BranchList.h"
#include "MultiChannelHistograms.h"
#include "PlotFuncs.h"

// Blue-white-red palette for the difference plot, filled in DrawResponse
const int n_div_cols = 21; // one colour per contour level, odd so the middle one is pure white
int div_palette[n_div_cols];

// Draw the CV response matrix for a variable next to its response in one
// special universe, plus the difference between them (special - CV), to
// help track down anomalies in the FF tests. Also calculates the efficiency
// in both universes, including the truth underflow/overflow bins.
//
// Usage: root -l -b -q 'DrawResponse.C("MuonMom","TotalEDep_Center_Gather_8")'
//        root -l -b -q 'DrawResponse.C("MuonMom")'   lists the available universes
//
// Output: Analysis/<var>/Plots/FFTest_Response/<universe>.png      responses
//         Analysis/<var>/Plots/FFTest_Response/<universe>_Eff.png  efficiencies

void DrawResponse(std::string var="MuonMom",std::string univ=""){

  gROOT->SetBatch(true);

  const std::string hist_file = AnalysisDir()+"/"+var+"/rootfiles/Histograms.root";
  if(!FilesExist({hist_file},var)) return;
  TFile* f_in = TFile::Open(hist_file.c_str());

  // List the universes if none (or an unknown one) was requested
  TDirectory* d_spec = f_in->GetDirectory("Response/Special");
  if(d_spec == nullptr){
    std::cout << "No special universes in " << hist_file << std::endl;
    f_in->Close();
    return;
  }
  if(univ == "" || d_spec->GetDirectory(univ.c_str()) == nullptr){
    if(univ != "") std::cout << "Universe " << univ << " not found in " << hist_file << std::endl;
    std::cout << "Available universes for " << var << ":" << std::endl;
    for(TObject* key : *d_spec->GetListOfKeys()) std::cout << "  " << key->GetName() << std::endl;
    f_in->Close();
    return;
  }

  // Restore the physical binning for drawing
  hist::MultiChannelHistogramManager mchm(var,true);
  mchm.LoadTemplates();
  TH2D* h_cv = (TH2D*)f_in->Get("Response/CV/h_Signal");
  TH2D* h_spec = (TH2D*)f_in->Get(("Response/Special/"+univ+"/h_Signal").c_str());
  if(h_cv == nullptr || h_spec == nullptr){
    std::cout << "Response matrix missing from " << hist_file << std::endl;
    f_in->Close();
    return;
  }
  mchm.RestoreRes(h_cv);
  mchm.RestoreRes(h_spec);

  TH2D* h_diff = (TH2D*)h_spec->Clone("h_diff");
  h_diff->SetDirectory(0);
  h_diff->Add(h_cv,-1);

  const std::string plot_dir = AnalysisDir()+"/"+var+"/Plots/FFTest_Response/";
  gSystem->mkdir(plot_dir.c_str(),true);

  TCanvas* c = new TCanvas("c_res","c_res",2400,700);
  c->Divide(3,1);

  // The colour palette is global, so each pad sets its own palette with a
  // TExec drawn after the histogram, which is then redrawn on top
  std::vector<TObject*> owned;

  // Diverging palette with white at zero for the difference
  double stops[3] = {0.0,0.5,1.0}, red[3] = {0.0,1.0,1.0}, green[3] = {0.0,1.0,0.0}, blue[3] = {1.0,1.0,0.0};
  const int first_col = TColor::CreateGradientColorTable(3,stops,red,green,blue,n_div_cols);
  for(int i=0;i<n_div_cols;i++) div_palette[i] = first_col+i;

  // CV and special universe on a common colour scale
  const double z_max = std::max(h_cv->GetMaximum(),h_spec->GetMaximum());
  std::vector<std::pair<TH2D*,std::string>> hists = {{h_cv,"CV Response"},{h_spec,univ+" Response"}};
  for(size_t i=0;i<hists.size();i++){
    c->cd(i+1);
    gPad->SetRightMargin(0.15);
    TH2D* h = hists.at(i).first;
    h->SetTitle(hists.at(i).second.c_str());
    h->SetStats(0);
    h->SetMinimum(0.0);
    h->SetMaximum(z_max);
    h->Draw("colz");
    TExec* ex = new TExec(Form("ex_res_%zu",i),"gStyle->SetPalette(kBird);");
    ex->Draw();
    owned.push_back(ex);
    h->Draw("colz same");
  }

  // Difference, on a symmetric diverging scale so zero is white
  c->cd(3);
  gPad->SetRightMargin(0.15);
  double d_max = std::max(std::abs(h_diff->GetMaximum()),std::abs(h_diff->GetMinimum()));
  if(d_max == 0) d_max = 1e-6;
  h_diff->SetTitle((univ+" - CV").c_str());
  h_diff->SetStats(0);
  h_diff->SetMinimum(-d_max);
  h_diff->SetMaximum(d_max);
  h_diff->SetContour(n_div_cols); // zero sits in the middle (white) level
  h_diff->Draw("colz");
  TExec* ex_diff = new TExec("ex_diff","gStyle->SetPalette(n_div_cols,div_palette);");
  ex_diff->Draw();
  owned.push_back(ex_diff);
  h_diff->Draw("colz same");

  const std::string out = plot_dir+univ+".png";
  c->Print(out.c_str());

  // Summarise where the two responses differ most
  int bx,by,bz;
  h_diff->GetBinXYZ(h_diff->GetMaximumBin(),bx,by,bz);
  int bx_min,by_min,bz_min;
  h_diff->GetBinXYZ(h_diff->GetMinimumBin(),bx_min,by_min,bz_min);
  std::cout << "Largest increase: " << h_diff->GetBinContent(bx,by)
            << " at true " << h_diff->GetXaxis()->GetBinCenter(bx) << ", reco " << h_diff->GetYaxis()->GetBinCenter(by) << std::endl;
  std::cout << "Largest decrease: " << h_diff->GetBinContent(bx_min,by_min)
            << " at true " << h_diff->GetXaxis()->GetBinCenter(bx_min) << ", reco " << h_diff->GetYaxis()->GetBinCenter(by_min) << std::endl;
  std::cout << "Wrote " << out << std::endl;

  delete c;
  for(TObject* o : owned) delete o;
  gStyle->SetPalette(kBird);

  // Efficiency in each universe. The response is normalised so each truth
  // column sums to the efficiency in that bin, so sum over every reco bin
  // including the reco underflow/overflow (as in Generators/GetEff.C). The
  // projection keeps the truth underflow/overflow bins too.
  TH1D* h_eff_cv = h_cv->ProjectionX("h_eff_cv",0,-1);
  TH1D* h_eff_spec = h_spec->ProjectionX("h_eff_spec",0,-1);
  for(TH1D* h : {h_eff_cv,h_eff_spec}){
    h->SetDirectory(0);
    h->GetXaxis()->SetTitle(h_cv->GetXaxis()->GetTitle());
    h->GetYaxis()->SetTitle("Efficiency");
  }

  const std::string out_eff = plot_dir+univ+"_Eff.png";
  pfs::DrawUnstacked({h_eff_cv,h_eff_spec},{kBlack,kRed+1},{"CV",univ},true,true,false,false,out_eff,"Efficiency");
  std::cout << "Wrote " << out_eff << std::endl;

  // Table of the efficiencies, bin by bin
  const int nb = h_eff_cv->GetNbinsX();
  std::cout << std::endl << "Efficiency in true " << h_cv->GetXaxis()->GetTitle() << std::endl;
  std::cout << Form("%-22s %10s %10s %10s","Bin","CV",univ.c_str(),"Diff") << std::endl;
  for(int i=0;i<=nb+1;i++){
    std::string bin = i == 0 ? "Underflow" : i == nb+1 ? "Overflow"
                    : Form("%.4g - %.4g",h_eff_cv->GetXaxis()->GetBinLowEdge(i),h_eff_cv->GetXaxis()->GetBinUpEdge(i));
    const double e_cv = h_eff_cv->GetBinContent(i), e_spec = h_eff_spec->GetBinContent(i);
    std::cout << Form("%-22s %10.4f %10.4f %+10.4f",bin.c_str(),e_cv,e_spec,e_spec-e_cv) << std::endl;
  }

  delete h_eff_cv;
  delete h_eff_spec;
  delete h_diff;
  delete h_cv;
  delete h_spec;
  f_in->Close();

}
