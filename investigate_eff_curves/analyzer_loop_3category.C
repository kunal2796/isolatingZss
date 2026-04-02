// investigating the dip in eff vs |p| curve for s vs ud
// truths_Z[b,c,s,u,d]
// 3 categories: 20-24, 24-38, >38 GeV

//#include <filesystem>
//#include <unistd.h>

#include <iostream>
#include <string>
#include <cmath>
#include <vector>

#include <TObject.h>
//#include <TObjArray.h>
#include <TClonesArray.h>
//#include <TTreeReader.h>
//#include <TTreeReaderValue.h>
#include "ROOT/RVec.hxx"
#include <TFile.h>
#include <TTree.h>
#include <TH1F.h>
// #include <TH2F.h>
#include <TMath.h>
// #include <TLorentzVector.h>
// #include <TSystem.h>
// #include <TInterpreter.h>

#include <TCanvas.h>
#include <TLegend.h>
// #include <TLegendEntry.h>
// #include <THStack.h>
// #include <TStyle.h>
// #include <TColor.h>

using namespace std;

int total_jets = 0, passed_s_jets = 0;
int high = 0, low = 0, mid = 0;
int p_20_25 = 0, p_25_30 = 0, p_30_35 = 0, p_35_40 = 0, p_40_bey = 0;

// hists for Z flavour
TH1F* h_nEl_low = new TH1F("h_nEl_low","Electron multiplicity",5,0,5);
TH1F* h_nMu_low = new TH1F("h_nMu_low","Muon multiplicity",5,0,5);
TH1F* h_nKaon90_low = new TH1F("h_nKaon90_low","Kaon multiplicity (90% eff)",10,0,10);
TH1F* h_nPion_low = new TH1F("h_nPion_low","Pion multiplicity",19,0,19);
//
TH1F* h_nEl_high = new TH1F("h_nEl_high","Electron multiplicity",5,0,5);
TH1F* h_nMu_high = new TH1F("h_nMu_high","Muon multiplicity",5,0,5);
TH1F* h_nKaon90_high = new TH1F("h_nKaon90_high","Kaon multiplicity (90% eff)",10,0,10);
TH1F* h_nPion_high = new TH1F("h_nPion_high","Pion multiplicity",19,0,19);
//
TH1F* h_nEl_mid = new TH1F("h_nEl_mid","Electron multiplicity",5,0,5);
TH1F* h_nMu_mid = new TH1F("h_nMu_mid","Muon multiplicity",5,0,5);
TH1F* h_nKaon90_mid = new TH1F("h_nKaon90_mid","Kaon multiplicity (90% eff)",10,0,10);
TH1F* h_nPion_mid = new TH1F("h_nPion_mid","Pion multiplicity",19,0,19);

void process_files(string inputfile)
{
  TFile* file = new TFile(inputfile.c_str(),"READ");
  TTree* tree1 = (TTree*) file->Get("deepntuplizer/tree");
  int nJets = tree1->GetEntries();
  total_jets += nJets;
  cout<<"Number of jets in "<<inputfile<<": "<<nJets<<endl;

  // gInterpreter->GenerateDictionary("vector<vector<float> >","vector");

  // for fiducial cuts
  Float_t jetP=0, jetTheta=0;
  tree1->SetBranchAddress("jets_p", &jetP);
  tree1->SetBranchAddress("jets_theta", &jetTheta);

  // truth flavours (ONLY CARE ABOUT S)
  // vector<vector<float>> *thruth_flav=0;
  // tree1->SetBranchAddress("truths_Z", &truth_flav)
  Int_t is_S=0;
  tree1->SetBranchAddress("isS", &is_S);

  Int_t nCRP=0;
  tree1->SetBranchAddress("nCRP", &nCRP);
  
  // multiplicities
  Float_t is_El[40], is_Mu[40], is_Kaon90[40], is_Pion[40];
  tree1->SetBranchAddress("RPj_charged_isElectron", &is_El);
  tree1->SetBranchAddress("RPj_charged_isMuon", &is_Mu);
  tree1->SetBranchAddress("RPj_charged_is_Kaon_smearedUniform090", &is_Kaon90);
  tree1->SetBranchAddress("RPj_charged_isPion", &is_Pion);

  cout<<"branches read"<<endl;

  //nEvents = 100;
  // event (jet?) loop
  for(unsigned int evt=0; evt<nJets; evt++)
  //  for(unsigned int evt=0; evt<10; evt++)
    {
      // CAUTION: evt here is index for a jet
      tree1->GetEntry(evt);

      // only interested in s-jets
      if(is_S != 1) continue;

      // fiducial cuts
      if(jetP < 20 || abs(TMath::Cos(jetTheta)) > 0.97) continue;

      passed_s_jets++;

      if(jetP < 25) p_20_25++;
      else if (jetP < 30) p_25_30++;
      else if (jetP < 35) p_30_35++;
      else if (jetP < 40) p_35_40++;
      else p_40_bey++;

      // cout<<"No. of constituents: "<<nCRP<<endl;
      int nEl=0, nMu=0, nPion=0, nKaon90=0;
      for(int j=0; j<nCRP; j++)
	{
	  if(is_El[j] == 1) nEl++;
	  if(is_Mu[j] == 1) nMu++;
	  if(is_Pion[j] == 1) nPion++;
	  if(is_Kaon90[j] == 1) nKaon90++;
	}

      // separate by jetP
      if(jetP < 24)
	{
	  low++;
	  //
	  h_nEl_low->Fill(nEl);
	  h_nMu_low->Fill(nMu);
	  h_nKaon90_low->Fill(nKaon90);
	  h_nPion_low->Fill(nPion);	      
	}
      else if(jetP > 24 && jetP < 38)
	{
	  mid++;
	  //
	  h_nEl_mid->Fill(nEl);
	  h_nMu_mid->Fill(nMu);
	  h_nKaon90_mid->Fill(nKaon90);
	  h_nPion_mid->Fill(nPion);
	}
      else
	{
	  high++;
	  //
	  h_nEl_high->Fill(nEl);
	  h_nMu_high->Fill(nMu);
	  h_nKaon90_high->Fill(nKaon90);
	  h_nPion_high->Fill(nPion);
	}

    }

  file->Close();
  cout<<inputfile<<" closed"<<endl;
  cout<<"====================="<<endl<<endl;
}

int main()
{
  string inputfile = "/home/kunal/FCCee/Zqq_features/investigate_zpeak_shoulder/chunk_10_wflavs_alldefns.root";
  process_files(inputfile);

  cout<<"total: "<<total_jets<<"-> passed: "<<passed_s_jets<<endl;
  cout<<"high: "<<high<<"; mid: "<<mid<<"; low: "<<low<<endl;

  cout<<"20-25 \t 25-30 \t 30-35 \t 35-40 \t 40+"<<endl;
  cout<<p_20_25<<" \t "<<p_25_30<<" \t "<<p_30_35<<" \t "<<p_35_40<<" \t "<<p_40_bey<<endl;

  TString histfname;
  histfname = "hists_investigate.root";
  TFile *histFile = new TFile(histfname,"RECREATE");

  //
  // int b_color = TColor::GetColor("#332288");
  // int c_color = TColor::GetColor("#44AA99");
  // int s_color = TColor::GetColor("#117733");
  // int u_color = TColor::GetColor("#AA4499");
  // int d_color = TColor::GetColor("#882255");

  //
  cout<<"plotting histograms now..."<<endl;
  //
  TCanvas *c5 = new TCanvas("c5","FCC-ee Delphes Simulation",700,700);
  h_nEl_high->DrawNormalized("hist");
  h_nEl_low->SetLineColor(kRed);
  h_nEl_low->DrawNormalized("hist SAME");
  h_nEl_mid->SetLineColor(kGreen);
  h_nEl_mid->DrawNormalized("hist SAME");
  auto legend5 = new TLegend(0.7,0.58,0.85,0.72);
  legend5->AddEntry(h_nEl_low,"|p| < 24 GeV","l C");
  legend5->AddEntry(h_nEl_mid,"24 < |p| < 38 GeV","l C");
  legend5->AddEntry(h_nEl_high,"|p| > 38 GeV","l C");
  legend5->Draw();

  //
  TCanvas *c6 = new TCanvas("c6","FCC-ee Delphes Simulation",700,700);
  h_nMu_high->DrawNormalized("hist");
  h_nMu_low->SetLineColor(kRed);
  h_nMu_low->DrawNormalized("hist SAME");
  h_nMu_mid->SetLineColor(kGreen);
  h_nMu_mid->DrawNormalized("hist SAME");
  auto legend6 = new TLegend(0.7,0.58,0.85,0.72);
  legend6->AddEntry(h_nMu_low,"|p| < 24 GeV","l C");
  legend6->AddEntry(h_nMu_mid,"24 < |p| < 38 GeV","l C");
  legend6->AddEntry(h_nMu_high,"|p| > 38 GeV","l C");
  legend6->Draw();

  //
  TCanvas *c7 = new TCanvas("c7","FCC-ee Delphes Simulation",700,700);
  h_nKaon90_low->SetLineColor(kRed);
  h_nKaon90_low->DrawNormalized("hist");
  h_nKaon90_mid->SetLineColor(kGreen);
  h_nKaon90_mid->DrawNormalized("hist SAME");
  h_nKaon90_high->DrawNormalized("hist SAME");
  auto legend7 = new TLegend(0.7,0.58,0.85,0.72);
  legend7->AddEntry(h_nKaon90_low,"|p| < 24 GeV","l C");
  legend7->AddEntry(h_nKaon90_mid,"24 < |p| < 38 GeV","l C");
  legend7->AddEntry(h_nKaon90_high,"|p| > 38 GeV","l C");
  legend7->Draw();

  //
  TCanvas *c8 = new TCanvas("c8","FCC-ee Delphes Simulation",700,700);
  h_nPion_low->SetLineColor(kRed);
  h_nPion_low->DrawNormalized("hist");
  h_nPion_mid->SetLineColor(kGreen);
  h_nPion_mid->DrawNormalized("hist SAME");
  h_nPion_high->DrawNormalized("hist SAME");
  auto legend8 = new TLegend(0.7,0.58,0.85,0.72);
  legend8->AddEntry(h_nPion_low,"|p| < 24 GeV","l C");
  legend8->AddEntry(h_nPion_mid,"24 < |p| < 38 GeV","l C");
  legend8->AddEntry(h_nPion_high,"|p| > 38 GeV","l C");
  legend8->Draw();

  //
  c5->Print("plots_3category/h_nEl.png");
  c6->Print("plots_3category/h_nMu.png");
  c7->Print("plots_3category/h_nKaon90.png");
  c8->Print("plots_3category/h_nPion.png");
  //  
  h_nEl_low->Write();
  h_nMu_low->Write();
  h_nKaon90_low->Write();
  h_nPion_low->Write();
  //  
  h_nEl_high->Write();
  h_nMu_high->Write();
  h_nKaon90_high->Write();
  h_nPion_high->Write();
  //  
  h_nEl_mid->Write();
  h_nMu_mid->Write();
  h_nKaon90_mid->Write();
  h_nPion_mid->Write();
  //
  histFile->Write();
  histFile->Close();
  cout<<"Histograms written to file and file closed"<<endl;

  cout<<endl;
  return -1;
}
