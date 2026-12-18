#include "TTree.h"
#include "TLeafF16.h"
#pragma link C++ class TLeafF16+;
#include "Funcs.h"

#pragma link C++ class std::vector<TLorentzVector>+;

// Copy a DISNtuple produced by Filter.C into a new file, keeping every
// existing branch and entry, with the option of adding new branches computed
// from the existing ones.
// Usage: root -l -b -q 'Filters/AddBranches.C("<in_dir>","<file>")'
// Output goes to out_dir (defaults to in_dir) as Extended_<file>

void AddBranches(std::string in_dir = "/exp/uboone/data/users/cthorpe/DIS/Lanpandircell/retupled/run1/",
                 std::string file = "Filtered_Merged_checkout_MCC9.10_Run123_v10_04_07_20_BNB_nu_overlay_surprise_reco2_hist_1.root",
                 std::string out_dir = "",
                 Long64_t max_entries = -1){

  GenerateDictionaries();

  if(out_dir.empty()) out_dir = in_dir;
  TFile* f_in = TFile::Open((in_dir+file).c_str());
  if(f_in == nullptr || f_in->IsZombie()) throw std::invalid_argument("Could not open " + in_dir + file);
  TTree* t_in = (TTree*)f_in->Get("DISNtuple");
  if(t_in == nullptr) throw std::invalid_argument("No DISNtuple tree in " + in_dir + file);

  // Existing branches needed to compute the new variables. Set the addresses
  // here, before cloning, so the output tree shares the same buffers.
  // Object branches must be read through pointers.
  bool has_muon_h8;
  TVector3* muon_mom_h8 = nullptr;
  std::vector<TLorentzVector>* protons_h8 = nullptr;
  t_in->SetBranchAddress("has_muon_h8",&has_muon_h8);
  t_in->SetBranchAddress("muon_mom_h8",&muon_mom_h8);
  t_in->SetBranchAddress("protons_h8",&protons_h8);

  TFile* f_out = new TFile((out_dir+"Extended_"+file).c_str(),"RECREATE");
  // Empty clone: same branch structure, entries are copied one by one in the loop below
  TTree* t_out = t_in->CloneTree(0);

  // New branches
  double muon_costheta_h8;
  double lead_proton_mom_h8;
  t_out->Branch("muon_costheta_h8",&muon_costheta_h8);
  t_out->Branch("lead_proton_mom_h8",&lead_proton_mom_h8);

  Long64_t entries = t_in->GetEntries();
  if(max_entries > 0 && max_entries < entries) entries = max_entries;

  for(Long64_t ientry=0;ientry<entries;ientry++){

    if(ientry % 20000 == 0) std::cout << "Entry " << ientry << "/" << entries << std::endl;

    t_in->GetEntry(ientry);

    // Compute the new variables, reset to defaults first
    muon_costheta_h8 = -1000;
    lead_proton_mom_h8 = -1000;

    if(has_muon_h8) muon_costheta_h8 = muon_mom_h8->CosTheta();
    if(protons_h8->size()) lead_proton_mom_h8 = protons_h8->at(0).Vect().Mag();

    t_out->Fill();

  }

  f_out->cd();
  t_out->Write();

  // Carry over anything else stored in the input file besides the tree
  TIter next(f_in->GetListOfKeys());
  while(TKey* key = (TKey*)next()){
    if(std::string(key->GetName()) == "DISNtuple") continue;
    TObject* obj = key->ReadObj();
    f_out->cd();
    obj->Write(key->GetName());
  }

  f_out->Close();
  f_in->Close();

}
