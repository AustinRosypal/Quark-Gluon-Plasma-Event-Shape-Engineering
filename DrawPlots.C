//void DrawPlots(string input = "/star/u/ajrosypal/AustinProject/out/localtest_SoS.root") {
void DrawPlots(string input = "/star/u/ajrosypal/AustinProject/out/r_is_point2_test.root") {

TFile*file = TFile::Open(input.c_str());

TH1F* ajr_NumJets = (TH1F*)gROOT->FindObject("ajr_NumJets");
TH1F* ajr_Leading = (TH1F*)gROOT->FindObject("ajr_Leading");
TH1F* ajr_Subleading = (TH1F*)gROOT->FindObject("ajr_Subleading");
TH1F* ajr_JetPhi = (TH1F*)gROOT->FindObject("ajr_JetPhi");
TH1F* ajr_JetEta = (TH1F*)gROOT->FindObject("ajr_JetEta");
TH2F* ajr_q2_pT = (TH2F*)gROOT->FindObject("ajr_q2_pT");
TH2F* ajr_JetpT = (TH2F*)gROOT->FindObject("ajr_JetpT");
//TH1D* ajr_raw_jet_pT = (TH1D*)gROOT->FindObject("ajr_raw_jet_pT");

ajr_NumJets->Scale(1.0/ajr_NumJets->Integral(), "width");
//ajr_raw_jet_pT->Scale(1.0/ajr_raw_jet_pT->Integral(), "width");

TCanvas*num = new TCanvas("num", "Number of Accepted Jets per Event");
num->SetGrid(0,0);
ajr_NumJets->Draw();
//TCanvas*pT_Jets = new TCanvas("pT_Jets", "p_{T} of All jets in Events");
//ajr_raw_jet_pT->Draw();
TCanvas*lead_sublead = new TCanvas("lead_sublead", "p_{T} of Accepted Leading and Subleading Jets per Event");
lead_sublead->Divide(1,2);
lead_sublead->cd(1);
gPad->SetGrid(0,0);
ajr_Leading->Draw();
lead_sublead->cd(2);
gPad->SetGrid(0,0);
ajr_Subleading->Draw();
TCanvas*geometry = new TCanvas("geometry", "Jet #eta and #phi Spectra");
geometry->Divide(1,2);
geometry->cd(1);
gPad->SetGrid(0,0);
ajr_JetPhi->Draw();
geometry->cd(2);
gPad->SetGrid(0,0);
ajr_JetEta->Draw();
TCanvas*q2pT = new TCanvas("q2pT", "Jet q_{2} as Function of Jet p_{T}");
q2pT->SetGrid(0,0);
ajr_q2_pT->Draw("colz");
TCanvas*jet_pT = new TCanvas("jet_pT", "Cumulative Jet p_{T}");
jet_pT->SetGrid(0,0);
ajr_JetpT->Draw("colz");
}

