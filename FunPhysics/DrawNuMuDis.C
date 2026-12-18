#include "Funcs.h"
#include "Systematics.h"
#include "PlotFuncs.h"
#include "MultiChannelHistograms.h"

using namespace syst;

// Draw the total reco distribution in each numu disappearance special
// universe made by FillNuMuDisHist.C, and the true signal distribution,
// with the CV (taken from Histograms.root as the CV in NuMuDis.root is not
// filled), with error bars from the total covariance. One figure per deltam2
// value, with the universes coloured by sin^2(2theta) and labelled by
// sin^2(2theta) and their chi2. Also calculates the
// chi2 between each oscillated histogram and the CV using the total covariance

void DrawNuMuDis(){

  const bool dbbw = true;
  const bool draw_o = true;
  const bool draw_u = true;

  std::vector<std::string> vars = {"MuonMom"};

  // Oscillation parameters of each universe
  TFile* f_osc = TFile::Open("../Flux/NuMuDisappearance.root");
  TTree* t_points = (TTree*)f_osc->Get("OscPoints");
  int point;
  double deltam2,sin22theta;
  t_points->SetBranchAddress("point",&point);
  t_points->SetBranchAddress("deltam2",&deltam2);
  t_points->SetBranchAddress("sin22theta",&sin22theta);
  const int npoints = t_points->GetEntries();
  std::vector<double> deltam2_v(npoints);
  std::vector<double> sin22theta_v(npoints);
  std::vector<double> deltam2_unique;
  for(int i_p=0;i_p<npoints;i_p++){
    t_points->GetEntry(i_p);
    deltam2_v.at(point) = deltam2;
    sin22theta_v.at(point) = sin22theta;
    if(!in_vec(deltam2_unique,deltam2)) deltam2_unique.push_back(deltam2);
  }
  f_osc->Close();

  // One colour per sin^2(2theta) value
  const std::vector<int> colors = {kBlue+1,kAzure+1,kCyan+1,kTeal+1,kGreen+2,kSpring+5,kYellow+1,kOrange+1,kOrange+7,kRed+1,kMagenta+1,kViolet+1};

  for(std::string label : vars){

    // Skip variables whose histograms haven't been generated
    const std::string rootfiles = AnalysisDir()+"/"+label+"/rootfiles/";
    if(!FilesExist({rootfiles+"NuMuDis.root",rootfiles+"Histograms.root"},label)) continue;

    std::string plot_dir = AnalysisDir()+"/"+label+"/Plots/NuMuDis/";
    gSystem->Exec(("mkdir -p "+plot_dir).c_str());

    TFile* f_in = TFile::Open((rootfiles+"NuMuDis.root").c_str());
    TFile* f_in_hist = TFile::Open((rootfiles+"Histograms.root").c_str());

    // Universe indices are only meaningful if NuMuDis.root was made with the same grid
    const int nuniv = ((TDirectory*)f_in->Get("Reco/Special"))->GetListOfKeys()->GetSize();
    if(nuniv != npoints)
      throw std::runtime_error("DrawNuMuDis: "+label+" NuMuDis.root has "+std::to_string(nuniv)+" universes but NuMuDisappearance.root has "+std::to_string(npoints)+" oscillation points, rerun FillNuMuDisHist.C");

    hist::MultiChannelHistogramManager mchm(label,true);
    if(label != "Norm") mchm.LoadTemplates();
    else mchm.SetTemplates("",1,0,1,1,0,1);

    // Draw the reco total and the true signal distributions
    for(bool truth : {false,true}){

      const std::string dir = truth ? "Truth" : "Reco";
      const std::string hist = truth ? "h_Signal" : "h_Tot";
      const std::string name = truth ? "Truth_Signal" : "Reco_Tot";
      const std::string cov = truth ? "Cov_Signal" : "Cov_Tot";

      // Set the CV errors from the diagonal of the total covariance
      TH1D* h_CV = (TH1D*)f_in_hist->Get((dir+"/CV/"+hist).c_str());
      TH2D* h_Cov = (TH2D*)f_in_hist->Get((dir+"/Cov/Total/"+cov).c_str());
      for(int i=0;i<h_CV->GetNbinsX()+2;i++) h_CV->SetBinError(i,sqrt(h_Cov->GetBinContent(i,i)));
      TH1D* h_CV_raw = h_CV;
      mchm.Restore(h_CV,"All",truth);

      // Chi2 between each oscillated histogram and the CV, calculated in the
      // numeric binning scheme before restoring the physics binning
      std::vector<TH1D*> h_v(npoints,nullptr);
      std::vector<double> chi2_v(npoints);
      int ndof = 0;
      std::cout << label << " " << dir << " chi2 with CV:" << std::endl;
      for(int i_p=0;i_p<npoints;i_p++){
        h_v.at(i_p) = (TH1D*)f_in->Get((dir+"/Special/NuMuDis_"+std::to_string(i_p)+"/"+hist).c_str());
        std::pair<double,int> chi2 = Chi2(h_CV_raw,h_v.at(i_p),h_Cov);
        chi2_v.at(i_p) = chi2.first;
        ndof = chi2.second;
        std::cout << "  dm2 = " << deltam2_v.at(i_p) << " sin22theta = " << sin22theta_v.at(i_p) << " chi2/ndof = " << chi2.first << "/" << chi2.second << std::endl;
        mchm.Restore(h_v.at(i_p),"All",truth);
        // Only draw error bars on the CV
        for(int i=0;i<h_v.at(i_p)->GetNbinsX()+2;i++) h_v.at(i_p)->SetBinError(i,0);
      }

      for(double dm2 : deltam2_unique){

        std::vector<TH1D*> h_draw = {h_CV};
        std::vector<int> draw_colors = {1};
        std::vector<std::string> legs = {Form("CV, #Deltam^{2} = %.2f eV^{2}",dm2)};
        for(int i_p=0;i_p<npoints;i_p++){
          if(deltam2_v.at(i_p) != dm2) continue;
          h_draw.push_back(h_v.at(i_p));
          draw_colors.push_back(colors.at((h_draw.size()-2)%colors.size()));
          legs.push_back(Form("%.3f (#chi^{2} = %.1f)",sin22theta_v.at(i_p),chi2_v.at(i_p)));
        }

        pfs::DrawUnstacked(h_draw,draw_colors,legs,draw_o,draw_u,true,dbbw,plot_dir+Form("%s_dm2_%.2f.png",name.c_str(),dm2));

      }

      // Map of chi2/ndof across the oscillation parameter grid, with each grid
      // point at the centre (in log space) of its bin
      std::vector<double> sin22theta_unique;
      for(double s2 : sin22theta_v) if(!in_vec(sin22theta_unique,s2)) sin22theta_unique.push_back(s2);
      std::sort(sin22theta_unique.begin(),sin22theta_unique.end());
      std::vector<double> deltam2_sorted = deltam2_unique;
      std::sort(deltam2_sorted.begin(),deltam2_sorted.end());
      auto LogEdges = [](const std::vector<double>& v){
        std::vector<double> edges;
        if(v.size() == 1) return std::vector<double>{v.at(0)/2,v.at(0)*2};
        edges.push_back(v.at(0)*v.at(0)/sqrt(v.at(0)*v.at(1)));
        for(size_t i=0;i<v.size()-1;i++) edges.push_back(sqrt(v.at(i)*v.at(i+1)));
        edges.push_back(v.back()*v.back()/sqrt(v.at(v.size()-2)*v.back()));
        return edges;
      };
      std::vector<double> x_edges = LogEdges(sin22theta_unique);
      std::vector<double> y_edges = LogEdges(deltam2_sorted);
      TH2D* h_chi2 = new TH2D(("h_chi2_"+name).c_str(),";sin^{2}2#theta;#Deltam^{2} [eV^{2}];#chi^{2}/ndof",x_edges.size()-1,&x_edges[0],y_edges.size()-1,&y_edges[0]);
      for(int i_p=0;i_p<npoints;i_p++)
        h_chi2->SetBinContent(h_chi2->FindBin(sin22theta_v.at(i_p),deltam2_v.at(i_p)),chi2_v.at(i_p)/ndof);
      TCanvas* c = new TCanvas("c","c",900,700);
      c->SetRightMargin(0.15);
      c->SetLeftMargin(0.12);
      c->SetLogx();
      c->SetLogy();
      h_chi2->SetStats(0);
      h_chi2->SetMarkerSize(0.8);
      h_chi2->GetXaxis()->SetMoreLogLabels();
      h_chi2->GetYaxis()->SetMoreLogLabels();
      gStyle->SetPaintTextFormat(".2f");
      h_chi2->Draw("COLZ TEXT");
      c->Print((plot_dir+name+"_Chi2Map.png").c_str());
      delete c;
      delete h_chi2;

    }

    f_in->Close();
    f_in_hist->Close();

  }

}
