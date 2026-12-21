#include "TASImage.h"
#include "Funcs.h"
#include "BranchList.h"
#include "WeightFuncs.h"
#include "MultiChannelHistograms.h"

// For each figure produced by CVTruthSpecRes in its Top5 folder, find the truth distribution
// (from Truth) and the special truth folded through the CV response (from
// SpecTruthCVRes) for the variable that was reweighted, and merge the three
// pngs side by side into a single png. The response matrices in the CV and 
// special universe are drawn underneath
//
// When split by protons (mode TrueNP or TrueRecoNP, see Funcs.h) each reco
// channel has its own figure, <universe>_CVTimesSpecRes_<reco ch>.png, and
// is combined with the SpecTruthCVRes plot of the same reco channel, with
// one row of response matrices per truth channel underneath

///////////////////////////////////////////////////////////////////////
// Work out which analysis variable a weight generator reweights

std::string ReweightedVar(const std::string& gen){

  const std::map<std::string,std::string> extra = {
    {"ExtraPi","NPi"},{"Extra2Pi","NPi"},
    {"ExtraP","NProt"},{"Extra1P","NProt"},{"Extra2P","NProt"},{"Extra3P","NProt"},{"ExtraNP","NProt"},
    {"ExtraG","NSh"},{"Extra2G","NSh"},
    {"ExtraPi0","NPi0"},{"Extra2Pi0","NPi0"}
  };
  if(extra.find(gen) != extra.end()) return extra.at(gen);

  const std::map<std::string,std::string> shape = {
    {"LeadProtonKEShape","LeadProtonKE"},{"MuonMomShape","MuonMom"},{"MuonAngleShape","MuonCosTheta"}
  };

  for(std::string sfx : {"_LH_Bias","_RH_Bias","_Center_Gather","_Center_Spread"}){
    if(gen.size() > sfx.size() && gen.compare(gen.size()-sfx.size(),sfx.size(),sfx) == 0){
      std::string base = gen.substr(0,gen.size()-sfx.size());
      if(shape.find(base) != shape.end()) return shape.at(base);
      return base;
    }
  }

  return "";

}

///////////////////////////////////////////////////////////////////////
// Index every png under a directory by its file name, so the plots can be
// found regardless of whether they sit in the top level, Top5 or Others

std::map<std::string,std::string> IndexPngs(const std::string& dir){
  std::map<std::string,std::string> index;
  if(gSystem->AccessPathName(dir.c_str())) return index;
  TString out = gSystem->GetFromPipe(("find "+dir+" -name '*.png'").c_str());
  std::unique_ptr<TObjArray> lines(out.Tokenize("\n"));
  for(int i=0;i<lines->GetEntries();i++){
    std::string path = ((TObjString*)lines->At(i))->GetString().Data();
    index[path.substr(path.find_last_of('/')+1)] = path;
  }
  return index;
}

///////////////////////////////////////////////////////////////////////
// Merge pngs into a single image, each inner vector is one row placed 
// side by side, rows are stacked vertically and centred

void MergePngs(const std::vector<std::vector<std::string>>& rows,const std::string& out){

  std::vector<std::vector<TImage*>> imgs;
  std::vector<UInt_t> row_w,row_h;
  UInt_t w = 0, h = 0;
  for(const auto& row : rows){
    imgs.push_back({});
    row_w.push_back(0);
    row_h.push_back(0);
    for(const std::string& f : row){
      imgs.back().push_back(TImage::Open(f.c_str()));
      row_w.back() += imgs.back().back()->GetWidth();
      row_h.back() = std::max(row_h.back(),imgs.back().back()->GetHeight());
    }
    w = std::max(w,row_w.back());
    h += row_h.back();
  }

  TASImage merged(w,h);
  merged.FillRectangle("#ffffff",0,0,w,h);
  Int_t y = 0;
  for(size_t i_r=0;i_r<imgs.size();i_r++){
    Int_t x = (w - row_w.at(i_r))/2;
    for(TImage* img : imgs.at(i_r)){
      merged.Merge(img,"alphablend",x,y);
      x += img->GetWidth();
      delete img;
    }
    y += row_h.at(i_r);
  }

  merged.WriteImage(out.c_str());

}

///////////////////////////////////////////////////////////////////////
// Efficiency as a function of the true variable. The response is normalised
// so each truth column sums to the efficiency in that bin (as in GetEff.C),
// summing over every reco bin including under/overflow.

TH1D* EfficiencyFromResponse(TH2D* h_res,const std::string& name){
  TH1D* h_eff = h_res->ProjectionX(name.c_str(),0,-1);
  h_eff->SetDirectory(0);
  return h_eff;
}

///////////////////////////////////////////////////////////////////////
// Draw the CV and special universe response matrices side by side,
// on a common colour scale, followed by a third panel comparing the
// efficiency in the two universes

void DrawResponsePair(TH2D* h_cv,TH2D* h_spec,const std::string& spec,const std::string& name,const std::string& ttl=""){

  TCanvas* c = new TCanvas("c_res","c_res",2400,600);
  c->Divide(3,1);

  // Response matrices
  const double z_max = std::max(h_cv->GetMaximum(),h_spec->GetMaximum());
  std::vector<std::pair<TH2D*,std::string>> hists = {{h_cv,"CV Response"+ttl},{h_spec,spec+" Response"+ttl}};
  for(size_t i=0;i<hists.size();i++){
    c->cd(i+1);
    gPad->SetRightMargin(0.15);
    TH2D* h = hists.at(i).first;
    h->SetTitle(hists.at(i).second.c_str());
    h->SetStats(0);
    h->SetMinimum(0.0);
    h->SetMaximum(z_max);
    h->Draw("colz");
  }

  // Efficiency in each universe, on its own axes
  c->cd(3);
  gPad->SetRightMargin(0.05);
  TH1D* h_eff_cv = EfficiencyFromResponse(h_cv,"h_eff_cv");
  TH1D* h_eff_spec = EfficiencyFromResponse(h_spec,"h_eff_spec");
  h_eff_cv->SetLineColor(kBlack);
  h_eff_cv->SetLineWidth(2);
  h_eff_spec->SetLineColor(kRed+1);
  h_eff_spec->SetLineWidth(2);
  h_eff_spec->SetLineStyle(2);

  // Leave headroom above the larger curve for the legend
  double eff_max = 0;
  for(TH1D* h : {h_eff_cv,h_eff_spec})
    for(int i=1;i<=h->GetNbinsX();i++) eff_max = std::max(eff_max,h->GetBinContent(i));
  eff_max = eff_max > 0 ? std::min(1.0,1.3*eff_max) : 1.0;

  h_eff_cv->SetTitle(("Efficiency"+ttl).c_str());
  h_eff_cv->SetStats(0);
  h_eff_cv->GetXaxis()->SetTitle(h_cv->GetXaxis()->GetTitle());
  h_eff_cv->GetYaxis()->SetTitle("Efficiency");
  h_eff_cv->SetMinimum(0.0);
  h_eff_cv->SetMaximum(eff_max);
  h_eff_cv->Draw("HIST");
  h_eff_spec->Draw("HIST same");

  TLegend* l = new TLegend(0.35,0.75,0.93,0.89);
  l->SetBorderSize(0);
  l->SetFillStyle(0);
  l->SetTextFont(42);
  l->AddEntry(h_eff_cv,"CV","L");
  l->AddEntry(h_eff_spec,spec.c_str(),"L");
  l->Draw();

  c->Print(name.c_str());
  delete c;
  // The canvas doesn't own the legend or efficiency histograms drawn on it
  delete l;
  delete h_eff_cv;
  delete h_eff_spec;

}

///////////////////////////////////////////////////////////////////////

// mode: proton multiplicity split, Inclusive, TrueNP or TrueRecoNP (see Funcs.h),
// empty uses $DIS_NP_MODE or Inclusive. Selects the channels and the Analysis directory.
void CombineFFTestPlots(std::string var_list="",std::string mode=""){

  gROOT->SetBatch(true);

  if(mode != "") SetNPMode(mode);
  std::cout << "CombineFFTestPlots: mode " << NPMode() << ", reading from " << AnalysisDir() << std::endl;
  const std::vector<std::string> channels_t = TrueChannels();
  const std::vector<std::string> channels_r = RecoChannels();

  std::vector<std::string> vars = var_names;
  // Override the variable list from the command line, e.g. root 'Macro.C("MuonMom,W")'
  if(var_list != "") vars = SplitString(var_list);

  const std::string fig_base = "_CVTimesSpecRes";

  // Cache the indices of the truth plots for each reweighted variable
  std::map<std::string,std::map<std::string,std::string>> truth_index, spectcvr_index;

  for(const std::string& label : vars){

    const std::string in_dir = AnalysisDir()+"/"+label+"/Plots/FFTest_CVTruthSpecRes/";
    const std::string out_dir = AnalysisDir()+"/"+label+"/Plots/FFTest_Combined/";
    // Only combine the plots for the universes in the Top5 folder (the five
    // weight generators with the largest chi2, as ranked by CVTruthSpecRes)
    std::map<std::string,std::string> figs = IndexPngs(in_dir+"Top5/");
    if(!figs.size()){
      std::cout << "No FFTest_CVTruthSpecRes/Top5 plots for " << label << ", skipping" << std::endl;
      continue;
    }
    const std::string rootfiles = AnalysisDir()+"/"+label+"/rootfiles/";
    if(!FilesExist({rootfiles+"Histograms.root"},label)) continue;
    std::cout << label << std::endl;
    gSystem->Exec(("rm -rf "+out_dir).c_str());

    // Response matrices for the measured variable, binning restored for drawing
    TFile* f_in = TFile::Open((rootfiles+"Histograms.root").c_str());
    hist::MultiChannelHistogramManager mchm(label,true);
    mchm.SetTrueChannelList(channels_t);
    mchm.SetRecoChannelList(channels_r);
    mchm.LoadTemplates();
    TH2D* h_Res_CV_Raw = (TH2D*)f_in->Get("Response/CV/h_Signal");

    int n_made = 0, n_missing = 0;
    std::set<std::string> missing_vars;

    for(const auto& fig : figs){

      const std::string& name = fig.first;

      // Find which reco channel the figure is for from its suffix,
      // _CVTimesSpecRes.png when inclusive, _CVTimesSpecRes_<ch>.png when split
      std::string ch_r = "", fig_sfx = "", ch_sfx = "";
      for(const std::string& ch : channels_r){
        const std::string sfx = ch == "All" ? "" : "_"+ch;
        const std::string full = fig_base+sfx+".png";
        if(name.size() > full.size() && name.compare(name.size()-full.size(),full.size(),full) == 0){
          ch_r = ch;
          fig_sfx = full;
          ch_sfx = sfx;
          break;
        }
      }
      if(ch_r == "") continue;

      // name = <generator>_<universe>_CVTimesSpecRes[_<reco ch>].png
      const std::string spec = name.substr(0,name.size()-fig_sfx.size());
      const std::string gen = spec.substr(0,spec.find_last_of('_'));
      const std::string rw_var = ReweightedVar(gen);
      if(rw_var == "") continue; // e.g. NuWro, which doesn't reweight a single variable

      if(truth_index.find(rw_var) == truth_index.end()){
        truth_index[rw_var] = IndexPngs(AnalysisDir()+"/"+rw_var+"/Plots/FFTest_Truth/");
        spectcvr_index[rw_var] = IndexPngs(AnalysisDir()+"/"+rw_var+"/Plots/FFTest_SpecTruthCVRes/");
      }

      const auto& ti = truth_index.at(rw_var);
      const auto& si = spectcvr_index.at(rw_var);
      auto it_t = ti.find(spec+"_Truth.png");
      auto it_s = si.find(spec+"_SpecTimesCVResStacked"+ch_sfx+".png");
      if(it_t == ti.end() || it_s == si.end()){
        n_missing++;
        missing_vars.insert(rw_var);
        continue;
      }

      // Mirror the layout of FFTest_CVTruthSpecRes/Top5 in the output
      std::string rel = fig.second.substr(in_dir.size());
      rel = rel.substr(0,rel.size()-fig_sfx.size()) + "_Combined" + ch_sfx + ".png";
      const std::string out = out_dir + rel;
      gSystem->mkdir(out.substr(0,out.find_last_of('/')).c_str(),true);

      // Draw the response matrices in the CV and special universe, one
      // row for each truth channel migrating into this reco channel
      TH2D* h_Res_Spec_Raw = (TH2D*)f_in->Get(("Response/Special/"+spec+"/h_Signal").c_str());
      if(h_Res_Spec_Raw == nullptr){
        std::cout << "  No special response for " << spec << ", skipping" << std::endl;
        continue;
      }
      std::vector<std::vector<std::string>> rows = {{fig.second,it_t->second,it_s->second}};
      std::vector<std::string> res_pngs;
      for(const std::string& ch_t : channels_t){
        const bool inclusive = ch_t == "All" && ch_r == "All";
        const std::string ttl = inclusive ? "" : " (true "+ch_t+", reco "+ch_r+")";
        TH2D* h_Res_CV = h_Res_CV_Raw;
        TH2D* h_Res_Spec = h_Res_Spec_Raw;
        mchm.RestoreRes(h_Res_CV,ch_t,ch_r);
        mchm.RestoreRes(h_Res_Spec,ch_t,ch_r);
        res_pngs.push_back(out.substr(0,out.size()-4) + "_Res_" + ch_t + "_tmp.png");
        DrawResponsePair(h_Res_CV,h_Res_Spec,spec,res_pngs.back(),ttl);
        rows.push_back({res_pngs.back()});
        delete h_Res_CV;
        delete h_Res_Spec;
      }
      delete h_Res_Spec_Raw;

      MergePngs(rows,out);
      for(const std::string& png : res_pngs) gSystem->Unlink(png.c_str());
      n_made++;

    }

    f_in->Close();

    std::cout << "  Made " << n_made << " combined plots in " << out_dir << std::endl;
    if(n_missing){
      std::cout << "  " << n_missing << " figures skipped, truth plots missing for reweighted variable(s):";
      for(const std::string& v : missing_vars) std::cout << " " << v;
      std::cout << std::endl;
    }

  }

}
