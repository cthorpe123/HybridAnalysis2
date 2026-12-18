#ifndef _Funcs_h_
#define _Funcs_h_

// Explicit includes so the macros also compile with ACLiC (root 'Macro.C+'),
// which doesn't add the headers the interpreter loads automatically
#include <vector>
#include <string>
#include <map>
#include <utility>
#include <functional>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <stdexcept>
#include "TSystem.h"
#include "TInterpreter.h"
#include "TROOT.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1.h"
#include "TH1D.h"
#include "TH2D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TVector3.h"
#include "TLorentzVector.h"
#include "TMatrixDSym.h"
#include "TMatrixD.h"
#include "TMath.h"

///////////////////////////////////////////////////////////////////////
// Proton multiplicity split modes. Every event is always processed, the
// mode only changes how signal (truth) and selected (reco) events are
// divided into channels, and where the outputs are written:
//   Inclusive  : truth and reco both in a single "All" channel   -> $DIS_ANALYSIS_DIR
//   TrueNP     : truth split by number of protons, reco "All"    -> $DIS_ANALYSIS_DIR_TrueNP
//   TrueRecoNP : truth and reco both split by number of protons  -> $DIS_ANALYSIS_DIR_TrueRecoNP
// Chosen with SetNPMode() (the macros' mode argument), else by the
// $DIS_NP_MODE environment variable, else Inclusive.

const std::vector<std::string> np_modes = {"Inclusive","TrueNP","TrueRecoNP"};
enum e_np_mode {kInclusive,kTrueNP,kTrueRecoNP};

// Proton multiplicity channels, the last one holds everything above it
const std::vector<std::string> np_channels = {"1p","2p","3p"};

std::string _np_mode = "";

void SetNPMode(std::string mode){
  if(std::find(np_modes.begin(),np_modes.end(),mode) == np_modes.end())
    throw std::invalid_argument("SetNPMode: unknown mode " + mode + ", options are Inclusive, TrueNP, TrueRecoNP");
  _np_mode = mode;
}

std::string NPMode(){
  if(_np_mode == ""){
    const char* env = std::getenv("DIS_NP_MODE");
    SetNPMode(env == nullptr || std::string(env).empty() ? "Inclusive" : std::string(env));
  }
  return _np_mode;
}

bool SplitTrueNP(){ return NPMode() != np_modes.at(kInclusive); }
bool SplitRecoNP(){ return NPMode() == np_modes.at(kTrueRecoNP); }

// Channel lists to give the histogram managers
std::vector<std::string> TrueChannels(){ return SplitTrueNP() ? np_channels : std::vector<std::string>{"All"}; }
std::vector<std::string> RecoChannels(){ return SplitRecoNP() ? np_channels : std::vector<std::string>{"All"}; }

// Channel an event with nprot protons belongs to
std::string NPChannel(int nprot){
  if(nprot < 1) return "0p"; // not in np_channels, signal and selected events always have >= 1 proton
  return np_channels.at(std::min((size_t)nprot,np_channels.size())-1);
}
std::string TrueChannel(int nprot){ return SplitTrueNP() ? NPChannel(nprot) : "All"; }
std::string RecoChannel(int nprot){ return SplitRecoNP() ? NPChannel(nprot) : "All"; }

///////////////////////////////////////////////////////////////////////
// Top level directory for analysis outputs, set by $DIS_ANALYSIS_DIR,
// with the proton split mode appended when it isn't Inclusive

std::string AnalysisDir(){
  const char* dir = std::getenv("DIS_ANALYSIS_DIR");
  if(dir == nullptr || std::string(dir).empty())
    throw std::runtime_error("AnalysisDir: DIS_ANALYSIS_DIR environment variable is not set");
  std::string out(dir);
  while(out.size() > 1 && out.back() == '/') out.pop_back();
  if(NPMode() != np_modes.at(kInclusive)) out += "_" + NPMode();
  return out;
}

///////////////////////////////////////////////////////////////////////
// Generate the std::vector<TLorentzVector> dictionary. ROOT writes the
// AutoDict_* files into the working directory, so temporarily move into
// $DIS_DICT_DIR (if set) to keep them out of the directory scripts are run from

// Split a delimited string ("a,b,c") into its non-empty pieces
std::vector<std::string> SplitString(const std::string& s,char delim=','){
  std::vector<std::string> out;
  size_t start = 0;
  while(start <= s.size()){
    size_t end = s.find(delim,start);
    if(end == std::string::npos) end = s.size();
    if(end > start) out.push_back(s.substr(start,end-start));
    start = end + 1;
  }
  return out;
}

// Check that every file in paths exists, printing any that are missing.
// Used by the plotting scripts to skip variables whose histograms haven't been made yet.
bool FilesExist(const std::vector<std::string>& paths,const std::string& label=""){
  bool ok = true;
  for(const std::string& p : paths){
    // AccessPathName returns true if the file can NOT be accessed
    if(gSystem->AccessPathName(p.c_str())){
      std::cout << "Missing " << p << std::endl;
      ok = false;
    }
  }
  if(!ok && label != "") std::cout << "Skipping " << label << std::endl;
  return ok;
}

void GenerateDictionaries(){
  const char* dir = std::getenv("DIS_DICT_DIR");
  const std::string cwd = gSystem->WorkingDirectory();
  if(dir != nullptr && !std::string(dir).empty()){
    gSystem->mkdir(dir,true);
    gSystem->ChangeDirectory(dir);
  }
  gInterpreter->GenerateDictionary("std::vector<TLorentzVector>","vector;TLorentzVector.h");
  gSystem->ChangeDirectory(cwd.c_str());
}

///////////////////////////////////////////////////////////////////////
// Fiducial volume definitions

const double FVxmin = 0.0;
const double FVxmax = 256.35;
const double FVymin = -115.53;
const double FVymax = 117.47;
const double FVzmin = 0.1;
const double FVzmax = 1036.9;
const double deadzmin = 675.1;
const double deadzmax = 775.1;

bool inActiveTPC(double x, double y, double z){
  if(x > FVxmax || x < FVxmin) return false;
  if(y > FVymax || y < FVymin) return false;
  if(z > FVzmax || z < FVzmin) return false;
  if(z > deadzmin && z < deadzmax) return false;
  return true;
}

const double padding = 10;
bool isContained(double x, double y, double z){
  if(x > FVxmax - padding || x < FVxmin + padding) return false;
  if(y > FVymax - padding || y < FVymin + padding) return false;
  if(z > FVzmax - padding || z < FVzmin + padding) return false;
  return true;
}

///////////////////////////////////////////////////////////////////////
// Cross Section Bits

const double NAvo = 6.022e23; 
const double deadz = deadzmax - deadzmin;
const double totz = FVzmax - FVzmin - deadz;
const double FVvol = (FVxmax - FVxmin)*(FVymax - FVymin)*totz;  // FV volume in cm3
const double rho = 1.4; // Density of LAr in g/cm3
const double FVmass = rho*FVvol; // Mass of FV in g 
const double FVtargs = (FVmass/40)*NAvo; // Number of Ar nuclei in FV

// total fluxes calculated from /pnfs/uboone/persistent/uboonebeam/bnb_gsimple/bnb_gsimple_fluxes_01.09.2019_463_hist/MCC9_FluxHist_volTPCActive.root
const double flux_numu = 7.37623e-10; // numu flux in nu/POT/cm2
const double flux_numubar = 4.55892e-11; // numubar flux in nu/POT/cm2

const double flux_isqlaw_corr = 0.98; // Correction for inverse square law over length of tpc, ratio of flux at front of tpc to centre of tpc

// Convert events into cross section in 10^-38 cm^2

double CrossSection(double events,double pot){
  return events/(flux_numu + flux_numubar)/pot/FVtargs/1e-38/flux_isqlaw_corr;
}

// Convert a histogram holding event counts to a cross section

void CrossSectionH(TH1D* h,double pot){
  for(int i_b=0;i_b<h->GetNbinsX()+2;i_b++){
    h->SetBinContent(i_b,CrossSection(h->GetBinContent(i_b),pot));
    h->SetBinError(i_b,CrossSection(h->GetBinError(i_b),pot));
  }
}

// Convert a covariance matrix in event counts into cross sections

void CrossSectionCov(TH2D* h_cov,double pot){
  for(int i=0;i<h_cov->GetNbinsX()+2;i++)
    for(int j=0;j<h_cov->GetNbinsY()+2;j++)
      h_cov->SetBinContent(i,j,CrossSection(CrossSection(h_cov->GetBinContent(i,j),pot),pot));
}

///////////////////////////////////////////////////////////////////////
// Particle thresholds/kinematics 

const double Mp = 0.938272; // PDG
const double Mn = 0.939565;
const double Eb = 0.03;
const double ml = 0.105658;
const double mpi = 0.139570;
const double mpi0 = 0.134977;
const double MA = 22*Mn + 18*Mp - 0.34381;
const double MA1 = MA - Mn;

std::map<int,std::pair<double,double>> thresholds = {
  {13,{0.1,100.0}},
  {2212,{0.35,5.0}},
  {211,{0.1,5.0}},
  {111,{0.0,5.0}},
  {22,{0.05,5.0}}
};

double ke(const TLorentzVector& p4){ return p4.E() - p4.M(); }


///////////////////////////////////////////////////////////////////////
// Take 2D hist and normalise each vertical strip to 1 

void Normalise(TH2D* h){
  for(int i_x=1;i_x<h->GetNbinsX()+1;i_x++){
    double content = 0.0;
    for(int i_y=1;i_y<h->GetNbinsY()+1;i_y++) content += h->GetBinContent(i_x,i_y);
    for(int i_y=1;i_y<h->GetNbinsY()+1;i_y++){
      h->SetBinContent(i_x,i_y,h->GetBinContent(i_x,i_y)/content);
      if(std::isnan(h->GetBinContent(i_x,i_y))) h->SetBinContent(i_x,i_y,0.0);
    }
  }
}

///////////////////////////////////////////////////////////////////////
// Take 1D hist divide by bin width 

inline bool ends_with(std::string const & value, std::string const & ending)
{
    if (ending.size() > value.size()) return false;
    return std::equal(ending.rbegin(), ending.rend(), value.rbegin());
}

void DivideByBinWidth(TH1D* h) {
  std::string name = static_cast<std::string>(h->GetName());
  if(ends_with(name,"_dbbw")) return;
  int NBins = h->GetXaxis()->GetNbins();
  for (int i=1;i<NBins+1;i++){
    double CurrentEntry = h->GetBinContent(i);
    double NewEntry = CurrentEntry / h->GetBinWidth(i);
    double CurrentError = h->GetBinError(i);
    double NewError = CurrentError / h->GetBinWidth(i);
    h->SetBinContent(i,NewEntry); 
    h->SetBinError(i,NewError); 
  }
  h->SetName((string(h->GetName())+"_dbbw").c_str());
}

///////////////////////////////////////////////////////////////////////
// Take 1D hist divide by bin width 

void DivideByBinWidth2D(TH2D* h) {
  std::string name = static_cast<std::string>(h->GetName());
  if(ends_with(name,"_dbbw")) return;
  int NBins_X = h->GetXaxis()->GetNbins();
  int NBins_Y = h->GetYaxis()->GetNbins();
  for (int i=1;i<NBins_X+1;i++){
    for (int j=1;j<NBins_Y+1;j++){
      double Area = h->GetXaxis()->GetBinWidth(i)*h->GetYaxis()->GetBinWidth(j);
      double CurrentEntry = h->GetBinContent(i,j);
      double NewEntry = CurrentEntry / Area;
      double CurrentError = h->GetBinError(i,j);
      double NewError = CurrentError / Area;
      h->SetBinContent(i,j,NewEntry); 
      h->SetBinError(i,j,NewError); 
    }
  }
  h->SetName((string(h->GetName())+"_dbbw").c_str());
}

///////////////////////////////////////////////////////////////////////
// Calculate bias/variance in reconstructed variable afo true variable 
// given their joint dist 

void GetBiasVariance(const TH2D* h_Data,TH1D*& h_Bias,TH1D*& h_Variance){

  int nbins_x = h_Data->GetNbinsX();
  int nbins_y = h_Data->GetNbinsY();

  for(int i=1;i<nbins_x+1;i++){
    double mean = 0.0;
    double events = 0.0;
    for(int j=1;j<nbins_y+1;j++){
      mean += h_Data->GetYaxis()->GetBinCenter(j)*h_Data->GetBinContent(i,j);
      events += h_Data->GetBinContent(i,j);
    }

    mean /= events;

    h_Bias->SetBinContent(i,(mean - h_Bias->GetBinCenter(i))/h_Bias->GetBinCenter(i));
    if(events == 0.0) h_Bias->SetBinContent(i,0);

    double var = 0.0; 
    for(int j=1;j<nbins_y+1;j++){
      var += (h_Data->GetYaxis()->GetBinCenter(j) - mean)*(h_Data->GetYaxis()->GetBinCenter(j) - mean)*h_Data->GetBinContent(i,j);
    }

    var /= events;    

    h_Variance->SetBinContent(i,var/mean/mean);
    if(events == 0.0) h_Variance->SetBinContent(i,0);

  }

}

///////////////////////////////////////////////////////////////////////
// Calculate bias in reconstructed variable afo true variable, given 
// their joint dist, weighted by error in each reco bin

void GetWeightedBias(const TH2D* h_Data,TH1D*& h_Bias){

  int nbins_x = h_Data->GetNbinsX();
  int nbins_y = h_Data->GetNbinsY();

  for(int i=1;i<nbins_x+1;i++){
    double mean = 0.0;
    double events = 0.0;
    double error2 = 0.0;
    for(int j=1;j<nbins_y+1;j++){
      mean += h_Data->GetYaxis()->GetBinCenter(j)*h_Data->GetBinContent(i,j);
      events += h_Data->GetBinContent(i,j);
      error2 += h_Data->GetBinContent(i,j)*h_Data->GetBinError(i,j)*h_Data->GetBinError(i,j);
    }

    mean /= events;
    error2 /= events*events;

    h_Bias->SetBinContent(i,(mean - h_Bias->GetBinCenter(i))/h_Bias->GetBinCenter(i));
    h_Bias->SetBinError(i,sqrt(error2)/h_Bias->GetBinCenter(i));

  }

}

///////////////////////////////////////////////////////////////////////
// TLorentzVector manipulation funcs

void SortTLorentzVector(std::vector<TLorentzVector>& p){
  std::sort(p.begin(),p.end(),[](const TLorentzVector &a, const TLorentzVector &b)
      { 
      return a.Vect().Mag() > b.Vect().Mag(); 
      });
}

TLorentzVector SumTLorentzVector(std::vector<TLorentzVector> p_v){
  TLorentzVector p_tot(0,0,0,0);
  for(TLorentzVector p : p_v) p_tot += p;
  return p_tot;
}

///////////////////////////////////////////////////////////////////////
// Make histogram with underflow/overflow 1 bin histograms that can be 
// plotted alongside 

void MakeOU(std::string label,TH1D* h,TH1D*& h_underflow,TH1D*& h_overflow,std::string u_label="Underflow",std::string o_label="Overflow",TH2D* h_cov=nullptr){

  // Don't register these in the current directory - the caller owns them and must delete them.
  // Otherwise, whenever two have the same name, ROOT warns and orphans the old one
  const bool add_dir = TH1::AddDirectoryStatus();
  TH1::AddDirectory(false);
  h_underflow = new TH1D(("h_underflow_"+label).c_str(),"",1,0.0,1.0);
  h_overflow = new TH1D(("h_overflow_"+label).c_str(),"",1,0.0,1.0);
  TH1::AddDirectory(add_dir);

  h_underflow->SetBinContent(1,h->GetBinContent(0));
  h_overflow->SetBinContent(1,h->GetBinContent(h->GetNbinsX()+1));

  if(h_cov != nullptr) h_underflow->SetBinError(1,sqrt(h_cov->GetBinContent(0,0)));
  else h_underflow->SetBinError(1,h->GetBinError(0));
  if(h_cov != nullptr) h_overflow->SetBinError(1,sqrt(h_cov->GetBinContent(h->GetNbinsX()+1,h->GetNbinsX()+1)));
  else h_overflow->SetBinError(1,h->GetBinError(h->GetNbinsX()+1));
  
  h_underflow->GetXaxis()->SetBinLabel(1,u_label.c_str());
  h_overflow->GetXaxis()->SetBinLabel(1,o_label.c_str());

}

///////////////////////////////////////////////////////////////////////
// Get maximum of hist with error bars 

double GetMax(const TH1D* h){
  double max = 0;
  for(int i=1;i<h->GetNbinsX()+1;i++) max = std::max(max,h->GetBinContent(i)+h->GetBinError(i));
  return max;
}

///////////////////////////////////////////////////////////////////////
// Unroll a 2D dist into one large 1D dist

TH1D* Unroll2DDist(TH2D* h,std::string name,std::vector<std::pair<int,int>> skip={}){

  int nbins_x = h->GetNbinsX();
  int nbins_y = h->GetNbinsY();
  int nbins = (nbins_x+2)*(nbins_y+2)-skip.size();
  TH1D* h_unroll = new TH1D(name.c_str(),"",nbins,0.5,nbins+0.5);

  int ctr = 1;
  for(int i=0;i<nbins_x+2;i++){
    for(int j=0;j<nbins_y+2;j++){
      if(std::find(skip.begin(),skip.end(),std::make_pair(i,j)) != skip.end()) continue;
      h_unroll->SetBinContent(ctr,h->GetBinContent(i,j));
      h_unroll->SetBinError(ctr,h->GetBinError(i,j));
      ctr++;
    }
  }

  return h_unroll;
}

///////////////////////////////////////////////////////////////////////
// Given the true dist and joint truth/reco dist for selected events
// renormalise the 2D hist to give the response 

void NormaliseResponse(TH1D* h_true,TH2D* h_true_reco){

  for(int i=0;i<h_true->GetNbinsX()+2;i++){
    double total_true = h_true->GetBinContent(i);
    if(total_true > 0){
      for(int j=0;j<h_true_reco->GetNbinsY()+2;j++){
        h_true_reco->SetBinContent(i,j,h_true_reco->GetBinContent(i,j)/total_true);
        h_true_reco->SetBinError(i,j,h_true_reco->GetBinError(i,j)/total_true);
      }
    }
  }

}

///////////////////////////////////////////////////////////////////////
// Given the true dist and joint truth/reco dist for selected events
// renormalise the 2D hist to give the response 

TH1D* Multiply(const TH1D* h_true,const TH2D* h_res,std::string name,bool over=true,bool under=true){

  if(h_true->GetNbinsX() != h_res->GetNbinsX())
    throw std::invalid_argument("Trying to multiply to histograms of incompatible shapes");

  std::vector<double> bins;
  for(int i=1;i<h_res->GetNbinsY()+2;i++) bins.push_back(h_res->GetYaxis()->GetBinLowEdge(i));
  int n_bins = bins.size()-1;
  double* bins_a = &bins[0];
    
  TH1D* h_reco = new TH1D(name.c_str(),"",n_bins,bins_a);

  int min_bin = under ? 0 : 1;  
  int max_bin_j = over ? h_reco->GetNbinsX()+2 : h_reco->GetNbinsX()+1;
  int max_bin_i = over ? h_true->GetNbinsX()+2 : h_true->GetNbinsX()+1;

  for(int j=min_bin;j<max_bin_j;j++){
    double content = 0.0;
    for(int i=min_bin;i<max_bin_i;i++){
      content += h_true->GetBinContent(i)*h_res->GetBinContent(i,j);
    }
    h_reco->SetBinContent(j,content);
  }

  return h_reco;
}

///////////////////////////////////////////////////////////////////////
// Convert a double to a string with precision 

template <typename T>
std::string to_string_with_precision(const T a_value, const int n = 6)
{
    std::ostringstream out;
    out.precision(n);
    out << std::fixed << a_value;
    return out.str();
}

///////////////////////////////////////////////////////////////////////
// Search a vector for element 

template <typename T>
bool in_vec(const std::vector<T>& vec,const T& val)
{
  return std::find(vec.begin(),vec.end(),val) != vec.end();
}

///////////////////////////////////////////////////////////////////////
// Make the string giving the channel name
std::string channel_str(int prot,int pi,int sh)
{
  return std::to_string(prot) + "p" + std::to_string(pi) + "pi" + std::to_string(sh) + "g";
}

///////////////////////////////////////////////////////////////////////
// Integral including underflow/overflow

double IntegralWithOU(const TH1D* h){
  return h->Integral("width") + h->GetBinContent(0) + h->GetBinContent(h->GetNbinsX()+1);
}

///////////////////////////////////////////////////////////////////////
// Add two histograms, sometimes root prints out spurious warinings
// about bin limits not matching, this is a workaround for that, use with
// caution

void ForceAddTH1D(TH1D* h1,TH1D* h2){
  for(int i=0;i<h1->GetNbinsX()+2;i++){
    double content = h1->GetBinContent(i) + h2->GetBinContent(i);
    double error = sqrt(pow(h1->GetBinError(i),2) + pow(h2->GetBinError(i),2));
    h1->SetBinContent(i,content);
    h1->SetBinError(i,error);
  }
}

///////////////////////////////////////////////////////////////////////

#endif
