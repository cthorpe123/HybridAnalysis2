#include "GetPOT.C"

void CheckFile(std::string file){

double POT = GetPOT(file)/1e20;
TFile* f = TFile::Open(file.c_str());
TTree* t_pd = static_cast<TTree*>(f->Get("nuselection/NeutrinoSelectionFilter"));
TTree* t_wc = static_cast<TTree*>(f->Get("wcpselection/T_PFeval"));
TTree* t_lt = static_cast<TTree*>(f->Get("lantern/EventTree"));
std::cout << "PD Events=" << t_pd->GetEntries() << " WC Events=" << t_wc->GetEntries() << " LT Events=" << t_lt->GetEntries() << std::endl;
std::cout << "PD Events/1e20 POT=" << t_pd->GetEntries()/POT << " WC Events/1e20 POT=" << t_wc->GetEntries()/POT << " LT Events/1e20 POT=" << t_lt->GetEntries()/POT << std::endl;
f->Close();

}
