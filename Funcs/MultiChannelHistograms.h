#ifndef _MultiChannelHistograms_h_
#define _MultiChannelHistograms_h_

#include "Histograms2.h"
#include "DetvarHistograms.h"
#include <string>
#include "TH1D.h"
#include "TH2D.h"

// Wrapper class that acts as an interface between functions trying to 
// performa analysis with multiple channels and the histogram manager 

namespace hist {

class MultiChannelHistogramManager {

  public:

    MultiChannelHistogramManager(std::string label,bool save_truth=false);
    void SetRecoChannelList(std::vector<std::string> ch_v={});
    void SetTrueChannelList(std::vector<std::string> ch_v={});
    void SetTemplates(std::string axis_title,int nbins_t,double low_t,double high_t,int nbins_r,double low_r,double high_r);
    void LoadTemplates();
    void DetvarMode(){ _detvar_mode = true; }
    void ReuseTruth(){ _reuse_truth = true; }
    void ReuseReco(){ _reuse_reco = true; }
    void MakeHM();    

    void FillTruthHistograms(bool sig,double var_t,bool load_syst,std::string ch="All",double weight=1.0);
    void FillRecoHistograms(bool sel,double var_r,bool load_syst,std::string ch="All",double weight=1.0);
    void FillHistograms2D(bool sig,bool sel,double var_t,double var_r,bool load_syst,std::string ch_t="All",std::string ch_r="All",double weight=1.0);
    void KeepAll(){ _keep_all = true; _hm.KeepAll(); _dhm.KeepAll(); }
    void Write(std::string filename=""){ 
      if(!_detvar_mode) _hm.Write(filename == "" ? "Histograms.root" : filename); 
      else _dhm.Write(filename == "" ? "Detvars.root" : filename);
     }

    void AddSpecialUniv(std::string name){ _hm.AddSpecialUniv(name); }
    void FillSpecialTruthHistograms(std::string name,bool sig,double var_t,double weight,std::string ch="All");
    void FillSpecialRecoHistograms(std::string name,bool sel,double var_r,double weight,std::string ch="All");
    void FillSpecialHistograms2D(std::string name,bool sig,bool sel,double var_t,double var_r,double weight,std::string ch_t="All",std::string ch_r="All");

    void Restore(TH1D*& h,std::string ch="All",bool truth=false) const;
    void Restore(TH2D*& h,std::string ch="All",bool truth=false) const;
    void RestoreRes(TH2D*& h,std::string ch_t="All",std::string ch_r="All") const;

    // Tools for working with all of the channels at once in the numeric binning scheme
    const std::vector<std::string>& Channels(bool truth=false) const { return truth ? _ch_list_t : _ch_list_r; }
    bool IsSplit(bool truth=false) const { return Channels(truth).size() > 1; }
    int NumericBin(double var,std::string ch="All",bool truth=false) const;
    std::vector<int> NumericBins(bool over,bool under,bool truth=false) const;
    TH1D* MakeNumericHist(std::string name,bool truth=false) const;
    void RestoreUnlessSplit(TH1D*& h,bool truth=false) const;
    void RestoreUnlessSplit(TH2D*& h,bool truth=false) const;
    TH1D* GetChannel(const TH1D* h,std::string ch="All",bool truth=false) const;

  private:

    const std::string _label;
    const bool _save_truth;
    bool _keep_all;
    bool _hm_loaded = false;  
    bool _detvar_mode = false;
    bool _template_set = false;

    // Reuse the template labelled "All" for every channel
    bool _reuse_truth = false;
    bool _reuse_reco = false;
 
    std::vector<std::string> _ch_list_r = {"All"};
    std::vector<std::string> _ch_list_t = {"All"};
    int _n_ch_r;
    int _n_ch_t;
    std::vector<TH1D*> _h_tp_v;
    std::vector<TH1D*> _h_tp_truth_v;
    std::vector<int> _offset_r;
    std::vector<int> _offset_t;
    int _tot_bins_r = 0;
    int _tot_bins_t = 0; 

    HistogramManager _hm;
    DetvarHistogramManager _dhm;

};

///////////////////////////////////////////////////////////////////////
// initial setup 

MultiChannelHistogramManager::MultiChannelHistogramManager(std::string label,bool save_truth) : _label(label), _save_truth(save_truth), _hm(label,save_truth), _dhm(label,save_truth)
{
  std::cout << "Setting up MultiChannelHistogramManager for " << _label << std::endl;
}

///////////////////////////////////////////////////////////////////////
// Set reco channels 

void MultiChannelHistogramManager::SetRecoChannelList(std::vector<std::string> ch_v)
{
  _ch_list_r = ch_v;
  _n_ch_r = _ch_list_r.size();
}

///////////////////////////////////////////////////////////////////////
// Set true channels 

void MultiChannelHistogramManager::SetTrueChannelList(std::vector<std::string> ch_v)
{
  _ch_list_t = ch_v;
  _n_ch_t = _ch_list_t.size();
}

///////////////////////////////////////////////////////////////////////
// Create the binning scheme 

void MultiChannelHistogramManager::LoadTemplates()
{
  if(_template_set) 
    throw std::invalid_argument("MultiChannelHistogramManager::LoadTemplates: Error, template is already set");

  TFile* f_tp = TFile::Open((AnalysisDir()+"/"+_label+"/rootfiles/BinningTemplate.root").c_str());

  // Check if multiple templates exist or not
  std::vector<const char*> keys;
  for(auto key : *f_tp->GetListOfKeys())
    keys.push_back(key->GetName());
  if(keys.size() == 1 && string(keys.at(0)) == "h_template_All") _reuse_reco = true; 
  keys.clear();

  if(!_reuse_reco) for(size_t i_ch=0;i_ch<_ch_list_r.size();i_ch++) _h_tp_v.push_back((TH1D*)f_tp->Get(("h_template_"+_ch_list_r.at(i_ch)).c_str()));
  else for(size_t i_ch=0;i_ch<_ch_list_r.size();i_ch++) _h_tp_v.push_back((TH1D*)f_tp->Get("h_template_All"));

  for(TH1D* h : _h_tp_v) h->SetDirectory(0);

  f_tp->Close();

  for(size_t i_ch=0;i_ch<_ch_list_r.size();i_ch++)
    _h_tp_v.at(i_ch)->SetName(("h_template_"+_ch_list_r.at(i_ch)+"_"+_label).c_str()); 

  if(_save_truth){

    TFile* f_tp_truth = TFile::Open((AnalysisDir()+"/"+_label+"/rootfiles/TruthBinningTemplate.root").c_str());

  // Check if multiple templates exist or not
    for(auto key : *f_tp_truth->GetListOfKeys())
      keys.push_back(key->GetName());
    if(keys.size() == 1 && string(keys.at(0)) == "h_template_All") _reuse_truth = true; 
    keys.clear();

    if(!_reuse_truth) for(size_t i_ch=0;i_ch<_ch_list_t.size();i_ch++) _h_tp_truth_v.push_back((TH1D*)f_tp_truth->Get(("h_template_"+_ch_list_t.at(i_ch)).c_str()));
    else for(size_t i_ch=0;i_ch<_ch_list_t.size();i_ch++) _h_tp_truth_v.push_back((TH1D*)f_tp_truth->Get("h_template_All"));

    for(TH1D* h : _h_tp_truth_v) h->SetDirectory(0);

    f_tp_truth->Close();

    for(size_t i_ch=0;i_ch<_ch_list_t.size();i_ch++)
      _h_tp_truth_v.at(i_ch)->SetName(("h_template_"+_ch_list_t.at(i_ch)+"_"+_label).c_str()); 

  }

  _tot_bins_r = 0;
  for(size_t i_ch=0;i_ch<_ch_list_r.size();i_ch++){
    _offset_r.push_back(_tot_bins_r); 
    _tot_bins_r += _h_tp_v.at(i_ch)->GetNbinsX()+2; 
  }
 
  if(_save_truth){
    _tot_bins_t = 0;
    for(size_t i_ch=0;i_ch<_ch_list_t.size();i_ch++){
      _offset_t.push_back(_tot_bins_t); 
      _tot_bins_t += _h_tp_truth_v.at(i_ch)->GetNbinsX()+2; 
    }
  }

  _template_set = true;

}

///////////////////////////////////////////////////////////////////////
// Create the binning scheme 

void MultiChannelHistogramManager::SetTemplates(std::string axis_title,int nbins_t,double low_t,double high_t,int nbins_r,double low_r,double high_r)
{
  // If templates not provided in file, generate the file here, will be needed later on
  // when using other scripts that call Restore without having access to the original templates

  system(("mkdir -p "+AnalysisDir()+"/"+_label+"/rootfiles/").c_str());

  TH1D* h_tp = new TH1D("h_template_All",axis_title.c_str(),nbins_r,low_r,high_r);
  TFile* f_tp = TFile::Open((AnalysisDir()+"/"+_label+"/rootfiles/BinningTemplate.root").c_str(),"RECREATE");
  h_tp->Write();
  f_tp->Close();
  delete h_tp;  

    if(_save_truth){
      TH1D* h_tp_truth = new TH1D("h_template_All",axis_title.c_str(),nbins_t,low_t,high_t);
      TFile* f_tp_truth = TFile::Open((AnalysisDir()+"/"+_label+"/rootfiles/TruthBinningTemplate.root").c_str(),"RECREATE");
      h_tp_truth->Write();
      f_tp_truth->Close();
      delete h_tp_truth;  
    }

  this->LoadTemplates();

}

///////////////////////////////////////////////////////////////////////
// Create the histogram manager object 

void MultiChannelHistogramManager::MakeHM()
{
  // Arrange the bins such that 0 corresponds to underflow of first channel, 1 the first bin of the first channel
  // and the last bin is the overflow of the last channel, and the second to last bin the hhighest bing of the last channel 
  if(_save_truth){
    if(!_detvar_mode) _hm.SetTemplate("",_tot_bins_t-2,0.5,_tot_bins_t-1.5,_tot_bins_r-2,0.5,_tot_bins_r-1.5);
    else _dhm.SetTemplate("",_tot_bins_t-2,0.5,_tot_bins_t-1.5,_tot_bins_r-2,0.5,_tot_bins_r-1.5);
  }
  else {
    if(!_detvar_mode) _hm.SetTemplate("",_tot_bins_r-2,0.5,_tot_bins_r-1.5);
    else _dhm.SetTemplate("",_tot_bins_r-2,0.5,_tot_bins_r-1.5);
  }

  bool _hm_loaded = true;  
}

///////////////////////////////////////////////////////////////////////
// Fill the histograms

void MultiChannelHistogramManager::FillRecoHistograms(bool sel,double var_r,bool load_syst,std::string ch,double weight)
{

  int ch_idx = -1;
  for(size_t i_ch=0;i_ch<_ch_list_r.size();i_ch++)
    if(ch == _ch_list_r.at(i_ch)) ch_idx = i_ch;  
  if(ch_idx == -1) return;
    
  int bin_r = _offset_r.at(ch_idx)+_h_tp_v.at(ch_idx)->FindBin(var_r);

  if(!_detvar_mode) _hm.FillRecoHistograms(sel,bin_r,load_syst,weight);
  else _dhm.FillRecoHistograms(sel,bin_r,load_syst,weight);
}

///////////////////////////////////////////////////////////////////////
// Fill the histograms

void MultiChannelHistogramManager::FillTruthHistograms(bool sig,double var_t,bool load_syst,std::string ch,double weight)
{
  int ch_idx = -1;
  for(size_t i_ch=0;i_ch<_ch_list_t.size();i_ch++)
    if(ch == _ch_list_t.at(i_ch)) ch_idx = i_ch;  
  if(ch_idx == -1) return;
  
  int bin_t = _offset_t.at(ch_idx)+_h_tp_truth_v.at(ch_idx)->FindBin(var_t);

  if(!_detvar_mode) _hm.FillTruthHistograms(sig,bin_t,load_syst,weight);
  else _dhm.FillTruthHistograms(sig,bin_t,load_syst,weight);

}

///////////////////////////////////////////////////////////////////////
// Fill the histograms

void MultiChannelHistogramManager::FillHistograms2D(bool sig,bool sel,double var_t,double var_r,bool load_syst,std::string ch_t,std::string ch_r,double weight)
{

  int ch_idx_t = -1;
  int bin_t = -1;
  for(size_t i_ch=0;i_ch<_ch_list_t.size();i_ch++)
    if(ch_t == _ch_list_t.at(i_ch)) ch_idx_t = i_ch;  

  // Event is signal and has valid channel
  bool sig_ch = sig && ch_idx_t != -1;
  if(sig_ch) bin_t = _offset_t.at(ch_idx_t)+_h_tp_truth_v.at(ch_idx_t)->FindBin(var_t);

  int ch_idx_r = -1;
  int bin_r = -1;
  for(size_t i_ch=0;i_ch<_ch_list_r.size();i_ch++)
    if(ch_r == _ch_list_r.at(i_ch)) ch_idx_r = i_ch;  

  // Event is selected and has valid channel
  bool sel_ch = sel && ch_idx_r != -1;
  if(sel_ch) bin_r = _offset_r.at(ch_idx_r)+_h_tp_v.at(ch_idx_r)->FindBin(var_r);
 
  if(!_detvar_mode) _hm.FillHistograms2D(sig_ch,sel_ch,bin_t,bin_r,load_syst,weight);
  else _dhm.FillHistograms2D(sig_ch,sel_ch,bin_t,bin_r,load_syst,weight);

}

///////////////////////////////////////////////////////////////////////
// Fill the special truth histograms

void MultiChannelHistogramManager::FillSpecialTruthHistograms(std::string name,bool sig,double var_t,double weight,std::string ch)
{
  if(_detvar_mode) return;
  
  int ch_idx = -1;
  for(size_t i_ch=0;i_ch<_ch_list_t.size();i_ch++)
    if(ch == _ch_list_t.at(i_ch)) ch_idx = i_ch;  
  if(ch_idx == -1) return;
  int bin_t = _offset_t.at(ch_idx)+_h_tp_truth_v.at(ch_idx)->FindBin(var_t);

  _hm.FillSpecialTruthHistograms(name,sig,bin_t,weight);
}

///////////////////////////////////////////////////////////////////////
// Fill the special reco histograms

void MultiChannelHistogramManager::FillSpecialRecoHistograms(std::string name,bool sel,double var_r,double weight,std::string ch)
{
  if(_detvar_mode) return;

  int ch_idx = -1;
  for(size_t i_ch=0;i_ch<_ch_list_r.size();i_ch++)
    if(ch == _ch_list_r.at(i_ch)) ch_idx = i_ch;  
  if(ch_idx == -1) return;
  int bin_r = _offset_r.at(ch_idx)+_h_tp_v.at(ch_idx)->FindBin(var_r);

  _hm.FillSpecialRecoHistograms(name,sel,bin_r,weight);
}

///////////////////////////////////////////////////////////////////////
// Fill the special histograms

void MultiChannelHistogramManager::FillSpecialHistograms2D(std::string name,bool sig,bool sel,double var_t,double var_r,double weight,std::string ch_t,std::string ch_r)
{
  if(_detvar_mode) return;

  int ch_idx_t = -1;
  int bin_t = -1;
  for(size_t i_ch=0;i_ch<_ch_list_t.size();i_ch++)
    if(ch_t == _ch_list_t.at(i_ch)) ch_idx_t = i_ch;  

  // Event is signal and has valid channel
  bool sig_ch = sig && ch_idx_t != -1;
  if(sig_ch) bin_t = _offset_t.at(ch_idx_t)+_h_tp_truth_v.at(ch_idx_t)->FindBin(var_t);

  int ch_idx_r = -1;
  int bin_r = -1;
  for(size_t i_ch=0;i_ch<_ch_list_r.size();i_ch++)
    if(ch_r == _ch_list_r.at(i_ch)) ch_idx_r = i_ch;  

  // Event is selected and has valid channel
  bool sel_ch = sel && ch_idx_r != -1;
  if(sel_ch) bin_r = _offset_r.at(ch_idx_r)+_h_tp_v.at(ch_idx_r)->FindBin(var_r);

  _hm.FillSpecialHistograms2D(name,sig_ch,sel_ch,bin_t,bin_r,weight);
}

///////////////////////////////////////////////////////////////////////
// Take a histogram with the numeric binning scheme in reco space and 
// convert it back to the physics variable binning scheme - currently
// only implemented for single reco channel

void MultiChannelHistogramManager::Restore(TH1D*& h,std::string ch,bool truth) const
{
  if(truth && !_save_truth)
    throw std::invalid_argument("Trying to restore truth binning when MultiChannelHistogramManager was initialised with save_truth=false");

  std::string name = string(h->GetName());

  const std::vector<std::string>& ch_list = truth ? _ch_list_t : _ch_list_r;

  int ch_idx = -1;
  for(size_t i_ch=0;i_ch<ch_list.size();i_ch++)
    if(ch == ch_list.at(i_ch)) ch_idx = i_ch;  

  if(ch_idx == -1) 
    throw std::invalid_argument("MultiChannelHistogramManager::Restore channel " +  ch + " not found");

  int offset = truth ? _offset_t.at(ch_idx) : _offset_r.at(ch_idx);

  TH1D* h_out = truth ? (TH1D*)_h_tp_truth_v.at(ch_idx)->Clone((name+"_tmp").c_str()) : (TH1D*)_h_tp_v.at(ch_idx)->Clone((name+"_tmp").c_str());  

  // bin 1 of numeric binning scheme is underflow physical binning scheme 
  for(int i=0;i<h_out->GetNbinsX()+2;i++){
    h_out->SetBinContent(i,h->GetBinContent(i+offset));
    h_out->SetBinError(i,h->GetBinError(i+offset));
  }
  
  //delete h;
  h = h_out;
  h->SetName((name+"_Restored").c_str());
  h->SetDirectory(0);

}

///////////////////////////////////////////////////////////////////////

void MultiChannelHistogramManager::Restore(TH2D*& h,std::string ch,bool truth) const
{

  std::string name = string(h->GetName());

  const std::vector<std::string>& ch_list = truth ? _ch_list_t : _ch_list_r;

  int ch_idx = -1;
  for(size_t i_ch=0;i_ch<ch_list.size();i_ch++)
    if(ch == ch_list.at(i_ch)) ch_idx = i_ch;  

  if(ch_idx == -1) 
    throw std::invalid_argument("MultiChannelHistogramManager::Restore channel " +  ch + " not found");

  int offset = truth ? _offset_t.at(ch_idx) : _offset_r.at(ch_idx);

  TH2D* h_out = Make2DHist(name,truth ? _h_tp_truth_v.at(ch_idx) : _h_tp_v.at(ch_idx));

  // Loop over the bins of this channel only, anything beyond them would be written into its overflow
  for(int i=0;i<h_out->GetNbinsX()+2;i++){
    for(int j=0;j<h_out->GetNbinsY()+2;j++){
      h_out->SetBinContent(i,j,h->GetBinContent(i+offset,j+offset));
      h_out->SetBinError(i,j,h->GetBinError(i+offset,j+offset));
    }
  } 

  //delete h;
  h = h_out;
  h->SetName((name+"_Restored").c_str());
  h->SetDirectory(0);

}

///////////////////////////////////////////////////////////////////////
// Restore the binning in a 2D joint/response histogram 

void MultiChannelHistogramManager::RestoreRes(TH2D*& h,std::string ch_t,std::string ch_r) const
{
  std::string name = string(h->GetName());
  //const char* x_label = h->GetXaxis()->GetTitle();
  //const char* y_label = h->GetYaxis()->GetTitle();

  int ch_idx_t = -1;
  for(size_t i_ch=0;i_ch<_ch_list_t.size();i_ch++)
    if(ch_t == _ch_list_t.at(i_ch)) ch_idx_t = i_ch;  

  if(ch_idx_t == -1) 
    throw std::invalid_argument("MultiChannelHistogramManager::Restore channel " +  ch_t + " not found");

  int ch_idx_r = -1;
  for(size_t i_ch=0;i_ch<_ch_list_r.size();i_ch++)
    if(ch_r == _ch_list_r.at(i_ch)) ch_idx_r = i_ch;  

  if(ch_idx_r == -1) 
    throw std::invalid_argument("MultiChannelHistogramManager::Restore channel " +  ch_r + " not found");

  const char* x_label = _h_tp_truth_v.at(ch_idx_t)->GetXaxis()->GetTitle();
  const char* y_label = _h_tp_v.at(ch_idx_r)->GetXaxis()->GetTitle();

  int offset_t = _offset_t.at(ch_idx_t);
  int offset_r = _offset_r.at(ch_idx_r);

  std::vector<double> boundaries_t,boundaries_r;
  for(int i=1;i<_h_tp_truth_v.at(ch_idx_t)->GetNbinsX()+2;i++) boundaries_t.push_back(_h_tp_truth_v.at(ch_idx_t)->GetBinLowEdge(i));
  for(int i=1;i<_h_tp_v.at(ch_idx_r)->GetNbinsX()+2;i++) boundaries_r.push_back(_h_tp_v.at(ch_idx_r)->GetBinLowEdge(i));

  TH2D* h_out = new TH2D("h_tmp","",boundaries_t.size()-1,&boundaries_t[0],boundaries_r.size()-1,&boundaries_r[0]);

  for(int i=0;i<h_out->GetNbinsX()+2;i++){
    for(int j=0;j<h_out->GetNbinsY()+2;j++){
      h_out->SetBinContent(i,j,h->GetBinContent(i+offset_t,j+offset_r));
      h_out->SetBinError(i,j,h->GetBinError(i+offset_t,j+offset_r));
    }
  }

  //delete h;
  h = h_out;
  h->SetName((name+"_Restored").c_str());
  h->GetXaxis()->SetTitle(x_label);
  h->GetYaxis()->SetTitle(y_label);
  h->SetDirectory(0);

}

///////////////////////////////////////////////////////////////////////
// Bin of the numeric binning scheme a value belongs to, -1 if there is
// no such channel

int MultiChannelHistogramManager::NumericBin(double var,std::string ch,bool truth) const
{
  const std::vector<std::string>& ch_list = Channels(truth);
  for(size_t i_ch=0;i_ch<ch_list.size();i_ch++)
    if(ch == ch_list.at(i_ch))
      return truth ? _offset_t.at(i_ch) + _h_tp_truth_v.at(i_ch)->FindBin(var) : _offset_r.at(i_ch) + _h_tp_v.at(i_ch)->FindBin(var);
  return -1;
}

///////////////////////////////////////////////////////////////////////
// List the bins of the numeric binning scheme, with or without the under
// and overflow bins of each channel. With several channels these sit in the
// middle of the numeric scheme, so can't be removed by just leaving out the
// first and last bins.

std::vector<int> MultiChannelHistogramManager::NumericBins(bool over,bool under,bool truth) const
{
  std::vector<int> bins;
  for(size_t i_ch=0;i_ch<Channels(truth).size();i_ch++){
    const int offset = truth ? _offset_t.at(i_ch) : _offset_r.at(i_ch);
    const int nbins = truth ? _h_tp_truth_v.at(i_ch)->GetNbinsX() : _h_tp_v.at(i_ch)->GetNbinsX();
    for(int i=(under ? 0 : 1);i<nbins+(over ? 2 : 1);i++) bins.push_back(offset+i);
  }
  return bins;
}

///////////////////////////////////////////////////////////////////////
// Make an empty histogram in the numeric binning scheme, the same as is
// used by MakeHM. Fill it with NumericBin.

TH1D* MultiChannelHistogramManager::MakeNumericHist(std::string name,bool truth) const
{
  const int tot_bins = truth ? _tot_bins_t : _tot_bins_r;
  TH1D* h = new TH1D(name.c_str(),"",tot_bins-2,0.5,tot_bins-1.5);
  h->SetDirectory(0);
  return h;
}

///////////////////////////////////////////////////////////////////////
// Restore the physics binning if there is only one channel. If there are 
// several, keep the numeric binning so the histogram still holds all of the
// channels (and the correlations between them). Like Restore, makes a new
// histogram and leaves the original alone.

void MultiChannelHistogramManager::RestoreUnlessSplit(TH1D*& h,bool truth) const
{
  if(!IsSplit(truth)){ Restore(h,Channels(truth).at(0),truth); return; }
  h = (TH1D*)h->Clone((string(h->GetName())+"_Numeric").c_str());
  h->GetXaxis()->SetTitle(truth ? "True Bin Number" : "Reco Bin Number");
  h->SetDirectory(0);
}

void MultiChannelHistogramManager::RestoreUnlessSplit(TH2D*& h,bool truth) const
{
  if(!IsSplit(truth)){ Restore(h,Channels(truth).at(0),truth); return; }
  h = (TH2D*)h->Clone((string(h->GetName())+"_Numeric").c_str());
  h->GetXaxis()->SetTitle(truth ? "True Bin Number" : "Reco Bin Number");
  h->GetYaxis()->SetTitle(truth ? "True Bin Number" : "Reco Bin Number");
  h->SetDirectory(0);
}

///////////////////////////////////////////////////////////////////////
// Copy of one channel, in the physics binning, of a histogram that has been 
// through RestoreUnlessSplit

TH1D* MultiChannelHistogramManager::GetChannel(const TH1D* h,std::string ch,bool truth) const
{
  TH1D* h_ch = (TH1D*)h->Clone((string(h->GetName())+"_"+ch).c_str());
  h_ch->SetDirectory(0);
  if(!IsSplit(truth)) return h_ch;
  TH1D* h_num = h_ch;
  Restore(h_ch,ch,truth);
  h_ch->GetYaxis()->SetTitle(h->GetYaxis()->GetTitle());
  delete h_num;
  return h_ch;
}

///////////////////////////////////////////////////////////////////////

}

#endif
