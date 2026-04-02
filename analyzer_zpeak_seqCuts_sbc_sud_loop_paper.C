// outputs z-peaks before and after tagging and the cut-flow table
// NOTE: chosen lumi in this script 100000 fb-1; final scaling performed in plots_zpeak.C (last checked on 03/06/24 -> 125000 fb-1)

// order in predictions score: b, c, s, u, d

// CUTS
// _c1 -> momentum cut
// _c2 -> theta cut
// _c3 -> s_bc cut
// _c4 -> s_ud cut

// PLOTS
// c3 -> s vs ud discriminant (before/after first cut)
// c4 -> s vs bc discriminant
// c6 -> s vs ud ROC
// c7 -> s vs bc ROC
// c2 -> Z peak plot (after first/second cut)

// TO-DO
// * plot discriminant at every step

//################### s vs bc #########################
//##      eff                mistag     discriminant ##
//## 0.989293+-0.000337086  0.100069       0.148     ## 10%
//## 0.541847+-0.000400992  0.0102185      0.928     ## 1%
//## 0.179645+-0.000609146  0.00109223     0.984     ## 0.1%

//################### s vs ud ##########################
//##      eff                mistag     discriminant  ##
//## 0.400343+-0.000440234  0.100252       0.582      ## 10% @ 10% s_bc
//## 0.392839+-0.000603231  0.100304       0.678      ## 10% @ 1% s_bc
//## 0.100528+-0.00105998   0.0100188      0.878      ## 1% @ 1% s_bc
//## 0.0198179+-0.00328701  0.00104551     0.968      ## 0.1% @ 0.1% s_bc

#include <iostream>
#include <array>
#include <cmath>
#include <vector>

#include <TObject.h>
//#include <TTreeReader.h>
//#include <TTreeReaderValue.h>
#include "ROOT/RVec.hxx"
#include <TFile.h>
#include <TTree.h>
#include <TH1F.h>
//#include <TH2I.h>
#include <TMath.h>
#include <TLorentzVector.h>
#include <TVector3.h>
#include <TSystem.h>
#include <TInterpreter.h>

#include <TCanvas.h>
#include <THStack.h>
#include <TGraph.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <TStyle.h>
#include <TColor.h>

using namespace std;

int total_jets = 0;
int total_b_jets = 0, total_c_jets = 0, total_u_jets = 0, total_d_jets = 0, total_s_jets = 0;

// kinematic cuts
float jet_p_cut = 20; // |p| > 20 GeV
float jet_cos_theta_cut = 0.97; // |cos(theta)| > 0.97

// WORKING POINTS
// WP=1 -> s_bc 10% & s_ud 10%
// WP=2 -> s_bc 1% & s_ud 10%
// WP=3 -> s_bc 1% & s_ud 1% -> paper
// WP=4 -> s_bc 0.1% & s_ud 0.1%
string s_bc_cut = "", s_ud_cut = "";
void choose_WP(int WP)
{
  if(WP==1)
    {
      s_bc_cut = "0.148";
      s_ud_cut = "0.582";
    }
  else if(WP==2)
    {
      s_bc_cut = "0.928";
      s_ud_cut = "0.678";
    }
  else if(WP==3)
    {
      s_bc_cut = "0.928";
      s_ud_cut = "0.878";
    }
  else if(WP==4)
    {
      s_bc_cut = "0.984";
      s_ud_cut = "0.968";
    }
}

// store variables
//
// vector<TLorentzVector> p4;
// vector<float> ievt;
// vector<float> isB_true, isC_true, isU_true, isD_true, isS_true; // truth flavour
//vector<float> isB, isC, isU, isD, isS;                          // tagged flavour
// vector<float> isS_UD, isS_UD_B, isS_UD_C, isS_UD_U, isS_UD_D, isS_UD_S; // s/(s+u+d) for true flavours b,c,uds
// vector<float> isS_BC, isS_BC_B, isS_BC_C, isS_BC_U, isS_BC_D, isS_BC_S; // s/(s+b+c) for true flavours b,c,uds

///////////////////////////////
TH1F* h_zmass_b = new TH1F("h_zmass_b","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_c = new TH1F("h_zmass_c","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_u = new TH1F("h_zmass_u","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_d = new TH1F("h_zmass_d","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_s = new TH1F("h_zmass_s","FCC-ee Delphes Simulation",100,40,110);
//
TH1F* h_zmass_b_afterc1 = new TH1F("h_zmass_b_afterc1","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_c_afterc1 = new TH1F("h_zmass_c_afterc1","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_u_afterc1 = new TH1F("h_zmass_u_afterc1","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_d_afterc1 = new TH1F("h_zmass_d_afterc1","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_s_afterc1 = new TH1F("h_zmass_s_afterc1","FCC-ee Delphes Simulation",100,40,110);
//
TH1F* h_zmass_b_afterc2 = new TH1F("h_zmass_b_afterc2","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_c_afterc2 = new TH1F("h_zmass_c_afterc2","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_u_afterc2 = new TH1F("h_zmass_u_afterc2","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_d_afterc2 = new TH1F("h_zmass_d_afterc2","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_s_afterc2 = new TH1F("h_zmass_s_afterc2","FCC-ee Delphes Simulation",100,40,110);
//
TH1F* h_zmass_b_afterc3 = new TH1F("h_zmass_b_afterc3","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_c_afterc3 = new TH1F("h_zmass_c_afterc3","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_u_afterc3 = new TH1F("h_zmass_u_afterc3","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_d_afterc3 = new TH1F("h_zmass_d_afterc3","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_s_afterc3 = new TH1F("h_zmass_s_afterc3","FCC-ee Delphes Simulation",100,40,110);
//
TH1F* h_zmass_b_afterc4 = new TH1F("h_zmass_b_afterc4","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_c_afterc4 = new TH1F("h_zmass_c_afterc4","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_u_afterc4 = new TH1F("h_zmass_u_afterc4","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_d_afterc4 = new TH1F("h_zmass_d_afterc4","FCC-ee Delphes Simulation",100,40,110);
TH1F* h_zmass_s_afterc4 = new TH1F("h_zmass_s_afterc4","FCC-ee Delphes Simulation",100,40,110);
//

void get_zmass(string inputfile, int f)
{
  // TFile *file = TFile::Open("eos_fullFiles_sf.root");
  // TTreeReader tree1("deepntuplizer/tree", file);
  // int nEvents = tree1.GetEntries();
  // cout<<"Number of Events: "<<nEvents<<endl;

  //TFile* file = new TFile("dijets_chunk_0.root","READ");
  //TTree* tree1 = (TTree*) file->Get("deepntuplizer/tree");
  //TFile* file = new TFile("chunk0.root","READ");

  TFile* file = new TFile(inputfile.c_str(),"READ");
  TTree* tree1 = (TTree*) file->Get("tree");
  int nJets = tree1->GetEntries();
  total_jets += nJets;
  if(f%20 == 0) cout<<"Number of jets in "<<inputfile<<": "<<nJets<<endl;
  // files consist of jets rather than events

  gInterpreter->GenerateDictionary("vector<vector<int> >","vector");

  // Read branches
  Float_t jetPx=0, jetPy=0, jetPz=0, jetE=0;
  tree1->SetBranchAddress("jets_px", &jetPx);
  tree1->SetBranchAddress("jets_py", &jetPy);
  tree1->SetBranchAddress("jets_pz", &jetPz);
  tree1->SetBranchAddress("jets_e", &jetE);
  //
  Float_t flav[5];
  tree1->SetBranchAddress("predicted", &flav);   // predicted scores
  //
  Float_t true_flav[5];
  tree1->SetBranchAddress("truths", &true_flav); // true flavours
  //
  Float_t i_evt=0;
  tree1->SetBranchAddress("event_index", &i_evt);// event numbers
  // CAREFUL while dealing with this - make sure association b/n jets is correct

  // event counter
  //int evt = 0;
      
  vector<float> isB_true, isC_true, isU_true, isD_true, isS_true; // truth flavour
  vector<float> isS_UD;//, isS_UD_B, isS_UD_C, isS_UD_U, isS_UD_D, isS_UD_S; // s/(s+u+d) for true flavours b,c,uds
  vector<float> isS_BC;//, isS_BC_B, isS_BC_C, isS_BC_U, isS_BC_D, isS_BC_S; // s/(s+b+c) for true flavours b,c,uds
  vector<TLorentzVector> p4;
  vector<float> ievt;

  // jet loop
  //nJets = 10;
  // while(tree.Next())
  for(unsigned int evt=0; evt<nJets; evt++)
    //for(unsigned int evt=0; evt<5; evt++)
    {
      tree1->GetEntry(evt);
	  
      TLorentzVector p4_Ji(jetPx,jetPy,jetPz,jetE);

      p4.push_back(p4_Ji);
      // //
      // //float new_i_evt = ((f+1)*1000000) + i_evt;
      float new_i_evt = i_evt;
      ievt.push_back(new_i_evt);
      // //
      isB_true.push_back(true_flav[0]);
      isC_true.push_back(true_flav[1]);
      isS_true.push_back(true_flav[2]);
      isU_true.push_back(true_flav[3]);
      isD_true.push_back(true_flav[4]);

      if (true_flav[0] == 1) total_b_jets++;
      else if (true_flav[1] == 1) total_c_jets++;
      else if (true_flav[2] == 1) total_s_jets++;
      else if (true_flav[3] == 1) total_u_jets++;
      else if (true_flav[4] == 1) total_d_jets++;

      // /*======================*/
      // cout<<flav[0]<<", "<<flav[1]<<", "<<flav[4]<<", "<<flav[2]<<", "<<flav[3]<<endl;
      // cout<<true_flav[0]<<", "<<true_flav[1]<<", "<<true_flav[4]<<", "<<true_flav[2]<<", "<<true_flav[3]<<endl;

      // define disciminants
      float s_ud = flav[2]/(flav[2]+flav[3]+flav[4]); // s vs ud
      float s_bc = flav[2]/(flav[0]+flav[1]+flav[2]); // s vs bc

      isS_BC.push_back(s_bc);
      isS_UD.push_back(s_ud);

      //evt++;

      // if((evt+1)%25000==0)
      // 	{
      // 	  cout<<evt+1<<" jets processed"<<endl;
      // 	  cout<<"====================="<<endl<<endl;
      // 	}
    }
  
  file->Close();
  if(f%20 == 0)
    {
      cout<<inputfile<<" closed"<<endl;
      cout<<"====================="<<endl<<endl;
    }

  TLorentzVector p4_J1, p4_J2;
  float ievt_J1=0, ievt_J2=0;
  float isB_J1=0, isC_J1=0, isU_J1=0, isD_J1=0, isS_J1=0;
  float isB_J2=0, isC_J2=0, isU_J2=0, isD_J2=0, isS_J2=0;
  float s_bc_J1=0, s_bc_J2=0;
  float s_ud_J1=0, s_ud_J2=0;

  if(ievt.size() % 2 != 0) cout<<"odd number of entries (WEIRD)"<<endl;
  int n_evt = ievt.size()/2;
  for(unsigned int i=0; i<n_evt; i++)
    {
      int j1 = 2*i;
      int j2 = 2*i + 1;
      p4_J1 = p4[j1];
      ievt_J1 = ievt[j1];
      isB_J1 = isB_true[j1];
      isC_J1 = isC_true[j1];
      isU_J1 = isU_true[j1];
      isD_J1 = isD_true[j1];
      isS_J1 = isS_true[j1];
      //
      s_bc_J1 = isS_BC[j1];
      s_ud_J1 = isS_UD[j1];
      //
      ievt_J2 = ievt[j2];
      if(ievt_J1 != ievt_J2) 
	{
	  cout<<"jets are not back to back in file#"<<f<<endl;
	  continue;
	}
      p4_J2 = p4[j2];
      isB_J2 = isB_true[j2];
      isC_J2 = isC_true[j2];
      isU_J2 = isU_true[j2];
      isD_J2 = isD_true[j2];
      isS_J2 = isS_true[j2];
      //
      s_bc_J2 = isS_BC[j2];
      s_ud_J2 = isS_UD[j2];
      //
      TLorentzVector p4_sum = p4_J1 + p4_J2;
      float invM = p4_sum.M();
      if(isB_J1==1 && isB_J2==1) h_zmass_b->Fill(invM);
      else if(isC_J1==1 && isC_J2==1) h_zmass_c->Fill(invM);
      else if(isU_J1==1 && isU_J2==1) h_zmass_u->Fill(invM);
      else if(isD_J1==1 && isD_J2==1) h_zmass_d->Fill(invM);
      else if(isS_J1==1 && isS_J2==1) h_zmass_s->Fill(invM);
      //
      // momentum and theta cut
      if(p4_J1.P() > jet_p_cut && p4_J2.P() > jet_p_cut)
	{
	  if(isB_J1==1 && isB_J2==1) h_zmass_b_afterc1->Fill(invM);
	  else if(isC_J1==1 && isC_J2==1) h_zmass_c_afterc1->Fill(invM);
	  else if(isU_J1==1 && isU_J2==1) h_zmass_u_afterc1->Fill(invM);
	  else if(isD_J1==1 && isD_J2==1) h_zmass_d_afterc1->Fill(invM);
	  else if(isS_J1==1 && isS_J2==1) h_zmass_s_afterc1->Fill(invM);
	  //
	  if(abs(TMath::Cos(p4_J1.Theta())) < jet_cos_theta_cut && abs(TMath::Cos(p4_J2.Theta())) < jet_cos_theta_cut)
	    {
	      if(isB_J1==1 && isB_J2==1) h_zmass_b_afterc2->Fill(invM);
	      else if(isC_J1==1 && isC_J2==1) h_zmass_c_afterc2->Fill(invM);
	      else if(isU_J1==1 && isU_J2==1) h_zmass_u_afterc2->Fill(invM);
	      else if(isD_J1==1 && isD_J2==1) h_zmass_d_afterc2->Fill(invM);
	      else if(isS_J1==1 && isS_J2==1) h_zmass_s_afterc2->Fill(invM);
	      //
	      // s_bc cut
	      if(s_bc_J1 > stof(s_bc_cut) && s_bc_J2 > stof(s_bc_cut))
		{
		  if(isB_J1==1 && isB_J2==1) h_zmass_b_afterc3->Fill(invM);
		  else if(isC_J1==1 && isC_J2==1) h_zmass_c_afterc3->Fill(invM);
		  else if(isU_J1==1 && isU_J2==1) h_zmass_u_afterc3->Fill(invM);
		  else if(isD_J1==1 && isD_J2==1) h_zmass_d_afterc3->Fill(invM);
		  else if(isS_J1==1 && isS_J2==1) h_zmass_s_afterc3->Fill(invM);
		  //
		  // s_ud cut
		  if(s_ud_J1 > stof(s_ud_cut) && s_ud_J2 > stof(s_ud_cut))
		    {
		      if(isB_J1==1 && isB_J2==1) h_zmass_b_afterc4->Fill(invM);
		      else if(isC_J1==1 && isC_J2==1) h_zmass_c_afterc4->Fill(invM);
		      else if(isU_J1==1 && isU_J2==1) h_zmass_u_afterc4->Fill(invM);
		      else if(isD_J1==1 && isD_J2==1) h_zmass_d_afterc4->Fill(invM);
		      else if(isS_J1==1 && isS_J2==1) h_zmass_s_afterc4->Fill(invM);
		    }
		}
	    }
	}
      // float isS_BC_J1=0; // s/(s+b+c)
      // float isS_BC_J2=0; // s/(s+b+c)
      // float isS_UD_J1=0; // s/(s+u+d)
      // float isS_UD_J2=0; // s/(s+u+d)
      //
      //cout<<"I'm in the first loop"<<endl;
    }
  isB_true.clear();
  isC_true.clear();
  isS_true.clear();
  isU_true.clear();
  isD_true.clear();
  isS_BC.clear();
  isS_UD.clear();
  ievt.clear();
  p4.clear();
  //p4 = NULL;
}

int main()
{
  // Choose working point
  int WP = 4; // WP definitions at the top
  choose_WP(WP);
  cout<<"Working Point "<<WP<<" chosen"<<endl;

  // Read files in loop
  for(int f = 11; f < 100; f++)
  //  for(int f = 11; f < 12; f++)
    {
      //string inputfile = "evaluated_files/raw_predictions_"+to_string(f)+".root";
      string inputfile = "/pnfs/iihe/fcc/store/user/eploerer/post_inference/02_06_23/p8_ee_Zbb_ecm91/raw_predictions_p8_ee_Zbb_ecm91_"+to_string(f)+".root";
      get_zmass(inputfile, f);
    }

  for(int f = 11; f < 100; f++)
  //for(int f = 11; f < 12; f++)
    {
      //string inputfile = "evaluated_files/raw_predictions_"+to_string(f)+".root";
      string inputfile = "/pnfs/iihe/fcc/store/user/eploerer/post_inference/02_06_23/p8_ee_Zcc_ecm91/raw_predictions_p8_ee_Zcc_ecm91_"+to_string(f)+".root";
      get_zmass(inputfile, f);
    }

  for(int f = 33; f < 300; f++)
    //for(int f = 33; f < 36; f++)
    {
      //string inputfile = "evaluated_files/raw_predictions_"+to_string(f)+".root";
      string inputfile = "/pnfs/iihe/fcc/store/user/eploerer/post_inference/02_06_23/p8_ee_Zuds_ecm91/raw_predictions_p8_ee_Zuds_ecm91_"+to_string(f)+".root";
      get_zmass(inputfile, f);
    }

  cout<<"total jets: "<<total_jets<<endl<<endl;

  //
  cout<<endl<<"CUT FLOW"<<endl;
  cout<<endl<<"Zbb"<<endl;
  cout<<"jet |p| > 20: pass="<<h_zmass_b_afterc1->GetEntries()<<", all = "<<total_b_jets/2<<" -- "<<float(h_zmass_b_afterc1->GetEntries())*100/float(total_b_jets/2)<<"%"<<endl;
  cout<<"|cos(theta)| < 0.97: pass="<<h_zmass_b_afterc2->GetEntries()<<", all = "<<h_zmass_b_afterc1->GetEntries()<<" -- "<<float(h_zmass_b_afterc2->GetEntries())*100/float(h_zmass_b_afterc1->GetEntries())<<"%"<<endl;
  cout<<"s_bc > "<<s_bc_cut<<": pass="<<h_zmass_b_afterc3->GetEntries()<<", all = "<<h_zmass_b_afterc2->GetEntries()<<" -- "<<float(h_zmass_b_afterc3->GetEntries())*100/float(h_zmass_b_afterc2->GetEntries())<<"%"<<endl;
  cout<<"s_ud > "<<s_ud_cut<<": pass="<<h_zmass_b_afterc4->GetEntries()<<", all = "<<h_zmass_b_afterc3->GetEntries()<<" -- "<<float(h_zmass_b_afterc4->GetEntries())*100/float(h_zmass_b_afterc3->GetEntries())<<"%"<<endl;
  //
  cout<<endl<<"Zcc"<<endl;
  cout<<"jet |p| > 20: pass="<<h_zmass_c_afterc1->GetEntries()<<", all = "<<total_c_jets/2<<" -- "<<float(h_zmass_c_afterc1->GetEntries())*100/float(total_c_jets/2)<<"%"<<endl;
  cout<<"|cos(theta)| < 0.97: pass="<<h_zmass_c_afterc2->GetEntries()<<", all = "<<h_zmass_c_afterc1->GetEntries()<<" -- "<<float(h_zmass_c_afterc2->GetEntries())*100/float(h_zmass_c_afterc1->GetEntries())<<"%"<<endl;
  cout<<"s_bc > "<<s_bc_cut<<": pass="<<h_zmass_c_afterc3->GetEntries()<<", all = "<<h_zmass_c_afterc2->GetEntries()<<" -- "<<float(h_zmass_c_afterc3->GetEntries())*100/float(h_zmass_c_afterc2->GetEntries())<<"%"<<endl;
  cout<<"s_ud > "<<s_ud_cut<<": pass="<<h_zmass_c_afterc4->GetEntries()<<", all = "<<h_zmass_c_afterc3->GetEntries()<<" -- "<<float(h_zmass_c_afterc4->GetEntries())*100/float(h_zmass_c_afterc3->GetEntries())<<"%"<<endl;
  //
  cout<<endl<<"Zss"<<endl;
  cout<<"jet |p| > 20: pass="<<h_zmass_s_afterc1->GetEntries()<<", all = "<<total_s_jets/2<<" -- "<<float(h_zmass_s_afterc1->GetEntries())*100/float(total_s_jets/2)<<"%"<<endl;
  cout<<"|cos(theta)| < 0.97: pass="<<h_zmass_s_afterc2->GetEntries()<<", all = "<<h_zmass_s_afterc1->GetEntries()<<" -- "<<float(h_zmass_s_afterc2->GetEntries())*100/float(h_zmass_s_afterc1->GetEntries())<<"%"<<endl;
  //
  cout<<endl<<"Zuu"<<endl;
  cout<<"jet |p| > 20: pass="<<h_zmass_u_afterc1->GetEntries()<<", all = "<<total_u_jets/2<<" -- "<<float(h_zmass_u_afterc1->GetEntries())*100/float(total_u_jets/2)<<"%"<<endl;
  cout<<"|cos(theta)| < 0.97: pass="<<h_zmass_u_afterc2->GetEntries()<<", all = "<<h_zmass_u_afterc1->GetEntries()<<" -- "<<float(h_zmass_u_afterc2->GetEntries())*100/float(h_zmass_u_afterc1->GetEntries())<<"%"<<endl;
  //
  cout<<endl<<"Zdd"<<endl;
  cout<<"jet |p| > 20: pass="<<h_zmass_d_afterc1->GetEntries()<<", all = "<<total_d_jets/2<<" -- "<<float(h_zmass_d_afterc1->GetEntries())*100/float(total_d_jets/2)<<"%"<<endl;
  cout<<"|cos(theta)| < 0.97: pass="<<h_zmass_d_afterc2->GetEntries()<<", all = "<<h_zmass_d_afterc1->GetEntries()<<" -- "<<float(h_zmass_d_afterc2->GetEntries())*100/float(h_zmass_d_afterc1->GetEntries())<<"%"<<endl;
  //
  cout<<endl<<"Zuds"<<endl;
  cout<<"jet |p| > 20 && |cos(theta)| < 0.97: pass="<<h_zmass_u_afterc2->GetEntries()+h_zmass_d_afterc2->GetEntries()+h_zmass_s_afterc2->GetEntries()<<", all = "<<(total_u_jets+total_d_jets+total_s_jets)/2<<" -- "<<float(h_zmass_u_afterc2->GetEntries()+h_zmass_d_afterc2->GetEntries()+h_zmass_s_afterc2->GetEntries())*100/float((total_u_jets+total_d_jets+total_s_jets)/2)<<"%"<<endl;
  cout<<"ss: pass="<<h_zmass_s_afterc2->GetEntries()<<", all= "<<h_zmass_u_afterc2->GetEntries()+h_zmass_d_afterc2->GetEntries()+h_zmass_s_afterc2->GetEntries()<<" -- "<<float(h_zmass_s_afterc2->GetEntries())*100/(float(h_zmass_u_afterc2->GetEntries()+h_zmass_d_afterc2->GetEntries()+h_zmass_s_afterc2->GetEntries()))<<"%"<<endl;
  cout<<"uu: pass="<<h_zmass_u_afterc2->GetEntries()<<", all= "<<h_zmass_u_afterc2->GetEntries()+h_zmass_d_afterc2->GetEntries()+h_zmass_s_afterc2->GetEntries()<<" -- "<<float(h_zmass_u_afterc2->GetEntries())*100/(float(h_zmass_u_afterc2->GetEntries()+h_zmass_d_afterc2->GetEntries()+h_zmass_s_afterc2->GetEntries()))<<"%"<<endl;
  cout<<"dd: pass="<<h_zmass_d_afterc2->GetEntries()<<", all= "<<h_zmass_u_afterc2->GetEntries()+h_zmass_d_afterc2->GetEntries()+h_zmass_s_afterc2->GetEntries()<<" -- "<<float(h_zmass_d_afterc2->GetEntries())*100/(float(h_zmass_u_afterc2->GetEntries()+h_zmass_d_afterc2->GetEntries()+h_zmass_s_afterc2->GetEntries()))<<"%"<<endl;
  cout<<"Zss: s_bc > "<<s_bc_cut<<": pass="<<h_zmass_s_afterc3->GetEntries()<<", all = "<<h_zmass_s_afterc2->GetEntries()<<" -- "<<float(h_zmass_s_afterc3->GetEntries())*100/float(h_zmass_s_afterc2->GetEntries())<<"%"<<endl;
  cout<<"Zss: s_ud > "<<s_ud_cut<<": pass="<<h_zmass_s_afterc4->GetEntries()<<", all = "<<h_zmass_s_afterc3->GetEntries()<<" -- "<<float(h_zmass_s_afterc4->GetEntries())*100/float(h_zmass_s_afterc3->GetEntries())<<"%"<<endl;
  cout<<"Zuu: s_bc > "<<s_bc_cut<<": pass="<<h_zmass_u_afterc3->GetEntries()<<", all = "<<h_zmass_u_afterc2->GetEntries()<<" -- "<<float(h_zmass_u_afterc3->GetEntries())*100/float(h_zmass_u_afterc2->GetEntries())<<"%"<<endl;
  cout<<"Zuu: s_ud > "<<s_ud_cut<<": pass="<<h_zmass_u_afterc4->GetEntries()<<", all = "<<h_zmass_u_afterc3->GetEntries()<<" -- "<<float(h_zmass_u_afterc4->GetEntries())*100/float(h_zmass_u_afterc3->GetEntries())<<"%"<<endl;
  cout<<"Zdd: s_bc > "<<s_bc_cut<<": pass="<<h_zmass_d_afterc3->GetEntries()<<", all = "<<h_zmass_d_afterc2->GetEntries()<<" -- "<<float(h_zmass_d_afterc3->GetEntries())*100/float(h_zmass_d_afterc2->GetEntries())<<"%"<<endl;
  cout<<"Zdd: s_ud > "<<s_ud_cut<<": pass="<<h_zmass_d_afterc4->GetEntries()<<", all = "<<h_zmass_d_afterc3->GetEntries()<<" -- "<<float(h_zmass_d_afterc4->GetEntries())*100/float(h_zmass_d_afterc3->GetEntries())<<"%"<<endl;
  
  // Calculate invariant mass for all events not just for once passing the cuts
  // comment out the second cuts to make plot for 1st step
  // vector<float> zmass_b_step1, zmass_c_step1, zmass_u_step1, zmass_d_step1, zmass_s_step1; // mistag ~ 10%
  // TLorentzVector p4_J1, p4_J2;
  // float ievt_J1=0, ievt_J2=0;
  // float isB_J1=0, isC_J1=0, isU_J1=0, isD_J1=0, isS_J1=0;
  // float isB_J2=0, isC_J2=0, isU_J2=0, isD_J2=0, isS_J2=0;
  // //
  // float isS_BC_J1=0; // s/(s+b+c)
  // float isS_BC_J2=0; // s/(s+b+c)
  // float isS_UD_J1=0; // s/(s+u+d)
  // float isS_UD_J2=0; // s/(s+u+d)

  //step1 (both jets > threshold)
  //
  // cout<<"calculating invariant mass ..."<<endl;
  // for(unsigned int i=0; i<ievt.size()-1; i++)
  //   {
  //     isS_BC_J1 = isS_BC[i];
  //     isS_UD_J1 = isS_UD[i];
  //     //
  //     if(isS_BC_J1 < 0.92) continue;  // step 1 cut
  //     //if(isS_UD_J1 < 0.45) continue; // step 2 cut [COMMENT OUT WHILE PLOTTING ONLY STEP 1]
  //     //
  //     p4_J1 = p4[i];
  //     ievt_J1 = ievt[i];
  //     isB_J1 = isB_true[i];
  //     isC_J1 = isC_true[i];
  //     isU_J1 = isU_true[i];
  //     isD_J1 = isD_true[i];
  //     isS_J1 = isS_true[i];
  //     //
  //     for(unsigned int j=i+1; j<ievt.size(); j++)
  // 	{
  // 	  ievt_J2 = ievt[j];
  // 	  if(ievt_J1 != ievt_J2) continue;
  // 	  //
  // 	  isS_BC_J2 = isS_BC[j];
  // 	  isS_UD_J2 = isS_UD[j];
  // 	  //
  // 	  if(isS_BC_J2 < 0.92) continue;  // step 1 cut
  // 	  //if(isS_UD_J2 < 0.45) continue; // step 2 cut [COMMENT OUT WHILE PLOTTING ONLY STEP 1]
  // 	  //
  // 	  p4_J2 = p4[j];
  // 	  isB_J2 = isB_true[j];
  // 	  isC_J2 = isC_true[j];
  // 	  isU_J2 = isU_true[j];
  // 	  isD_J2 = isD_true[j];
  // 	  isS_J2 = isS_true[j];
  // 	  //
  // 	  TLorentzVector p4_sum = p4_J1 + p4_J2;
  // 	  float invM = p4_sum.M();
  // 	  if(isB_J1==1 && isB_J2==1) zmass_b_step1.push_back(invM);
  // 	  else if(isC_J1==1 && isC_J2==1) zmass_c_step1.push_back(invM);
  // 	  else if(isU_J1==1 && isU_J2==1) zmass_u_step1.push_back(invM);
  // 	  else if(isD_J1==1 && isD_J2==1) zmass_d_step1.push_back(invM);
  // 	  else if(isS_J1==1 && isS_J2==1) zmass_s_step1.push_back(invM);

  // 	}

  //     if(i==50000) cout<<"outer loop ran over "<<i<<" jets"<<endl;
  //     //if(i==1500000) cout<<"almost done :D"<<endl;
  //   }

  //

  // TString histfname;
  // histfname = "hists_zpeak.root";
  // TFile *histFile = new TFile(histfname,"RECREATE");

  // lumniosity
  //total_jets = 1375938;
  float nEvents = (float)total_jets/(float)2;
  float n_bEvents = (float)total_b_jets/(float)2;
  float n_cEvents = (float)total_c_jets/(float)2;
  float n_uEvents = (float)total_u_jets/(float)2;
  float n_dEvents = (float)total_d_jets/(float)2;
  float n_sEvents = (float)total_s_jets/(float)2;
  float sigma = 4.11e07; // fb; hadronic (Z->qq)
  float lum = nEvents / sigma; // fb^-1
  string luminosity = "#int L = "+to_string(lum)+" fb^{-1}";
  //
  cout<<endl<<"Integrated Luminosity = "<<lum<<" fb^-1"<<endl;
  cout<<"xsec (ee->Z) =          "<<sigma<<" fb"<<endl<<endl;

  float chosen_lumi = 100000; // fb-1 (approximating 6e12 Z events)
  // DISAGREEMENT BETWEEN MY CALCULATIONS AND NUMBER QUOTED IN FCC TABLE
  // float scale_factor = 150000/lum; // CAUTION: instead of using a common factor, scale every flavour properly
  // cout<<endl<<"Scaling by a factor of "<<scale_factor<<" to get the luminosity of "<<chosen_lumi<<" fb^-1"<<endl;
  //luminosity = "#int L = "+to_string(chosen_lumi)+" fb^{-1}";
  luminosity = "L = 100 ab^{-1}";

  float n_hadronic = chosen_lumi * sigma;
  float scale_factor_b = 0.1512 * n_hadronic / n_bEvents;
  float scale_factor_c = 0.1203 * n_hadronic / n_cEvents;
  float scale_factor_u = 0.1117 * n_hadronic / n_uEvents;
  float scale_factor_d = 0.1584 * n_hadronic / n_dEvents;
  float scale_factor_s = 0.1584 * n_hadronic / n_sEvents;
  cout<<"Total jets (b, c, u, d, s): "<<total_b_jets<<", "<<total_c_jets<<", "<<total_u_jets<<", "<<total_d_jets<<", "<<total_s_jets<<endl;
  cout<<"Scale factors (b, c, u, d, s): "<<scale_factor_b<<", "<<scale_factor_c<<", "<<scale_factor_u<<", "<<scale_factor_d<<", "<<scale_factor_s<<endl;

  // Scaling for higher luminosity
  cout<<"scaling histograms..."<<endl;
  h_zmass_b->Scale(scale_factor_b);
  h_zmass_c->Scale(scale_factor_c);
  h_zmass_u->Scale(scale_factor_u);
  h_zmass_d->Scale(scale_factor_d);
  h_zmass_s->Scale(scale_factor_s);
  //
  h_zmass_b_afterc2->Scale(scale_factor_b);
  h_zmass_c_afterc2->Scale(scale_factor_c);
  h_zmass_u_afterc2->Scale(scale_factor_u);
  h_zmass_d_afterc2->Scale(scale_factor_d);
  h_zmass_s_afterc2->Scale(scale_factor_s);
  //
  h_zmass_b_afterc3->Scale(scale_factor_b);
  h_zmass_c_afterc3->Scale(scale_factor_c);
  h_zmass_u_afterc3->Scale(scale_factor_u);
  h_zmass_d_afterc3->Scale(scale_factor_d);
  h_zmass_s_afterc3->Scale(scale_factor_s);
  //
  h_zmass_b_afterc4->Scale(scale_factor_b);
  h_zmass_c_afterc4->Scale(scale_factor_c);
  h_zmass_u_afterc4->Scale(scale_factor_u);
  h_zmass_d_afterc4->Scale(scale_factor_d);
  h_zmass_s_afterc4->Scale(scale_factor_s);

  cout<<endl<<"CUT FLOW (after scaling)"<<endl;
  cout<<endl<<"Zbb"<<endl;
  cout<<"jet |p| > 20 && |cos(theta)| < 0.97: pass="<<h_zmass_b_afterc2->Integral()<<", all = "<<total_b_jets/2<<" -- "<<float(h_zmass_b_afterc2->Integral())*100/float(total_b_jets/2)<<"%"<<endl;
  cout<<"s_bc > "<<s_bc_cut<<": pass="<<h_zmass_b_afterc3->Integral()<<", all = "<<h_zmass_b_afterc2->Integral()<<" -- "<<float(h_zmass_b_afterc3->Integral())*100/float(h_zmass_b_afterc2->Integral())<<"%"<<endl;
  cout<<"s_ud > "<<s_ud_cut<<": pass="<<h_zmass_b_afterc4->Integral()<<", all = "<<h_zmass_b_afterc3->Integral()<<" -- "<<float(h_zmass_b_afterc4->Integral())*100/float(h_zmass_b_afterc3->Integral())<<"%"<<endl;
  //
  cout<<endl<<"Zcc"<<endl;
  cout<<"jet |p| > 20 && |cos(theta)| < 0.97: pass="<<h_zmass_c_afterc2->Integral()<<", all = "<<total_c_jets/2<<" -- "<<float(h_zmass_c_afterc2->Integral())*100/float(total_c_jets/2)<<"%"<<endl;
  cout<<"s_bc > "<<s_bc_cut<<": pass="<<h_zmass_c_afterc3->Integral()<<", all = "<<h_zmass_c_afterc2->Integral()<<" -- "<<float(h_zmass_c_afterc3->Integral())*100/float(h_zmass_c_afterc2->Integral())<<"%"<<endl;
  cout<<"s_ud > "<<s_ud_cut<<": pass="<<h_zmass_c_afterc4->Integral()<<", all = "<<h_zmass_c_afterc3->Integral()<<" -- "<<float(h_zmass_c_afterc4->Integral())*100/float(h_zmass_c_afterc3->Integral())<<"%"<<endl;
  //
  cout<<endl<<"Zuds"<<endl;
  cout<<"jet |p| > 20 && |cos(theta)| < 0.97: pass="<<h_zmass_u_afterc2->Integral()+h_zmass_d_afterc2->Integral()+h_zmass_s_afterc2->Integral()<<", all = "<<(total_u_jets+total_d_jets+total_s_jets)/2<<" -- "<<float(h_zmass_u_afterc2->Integral()+h_zmass_d_afterc2->Integral()+h_zmass_s_afterc2->Integral())*100/float((total_u_jets+total_d_jets+total_s_jets)/2)<<"%"<<endl;
  cout<<"ss: pass="<<h_zmass_s_afterc2->Integral()<<", all= "<<h_zmass_u_afterc2->Integral()+h_zmass_d_afterc2->Integral()+h_zmass_s_afterc2->Integral()<<" -- "<<float(h_zmass_s_afterc2->Integral())*100/(float(h_zmass_u_afterc2->Integral()+h_zmass_d_afterc2->Integral()+h_zmass_s_afterc2->Integral()))<<"%"<<endl;
  cout<<"uu: pass="<<h_zmass_u_afterc2->Integral()<<", all= "<<h_zmass_u_afterc2->Integral()+h_zmass_d_afterc2->Integral()+h_zmass_s_afterc2->Integral()<<" -- "<<float(h_zmass_u_afterc2->Integral())*100/(float(h_zmass_u_afterc2->Integral()+h_zmass_d_afterc2->Integral()+h_zmass_s_afterc2->Integral()))<<"%"<<endl;
  cout<<"dd: pass="<<h_zmass_d_afterc2->Integral()<<", all= "<<h_zmass_u_afterc2->Integral()+h_zmass_d_afterc2->Integral()+h_zmass_s_afterc2->Integral()<<" -- "<<float(h_zmass_d_afterc2->Integral())*100/(float(h_zmass_u_afterc2->Integral()+h_zmass_d_afterc2->Integral()+h_zmass_s_afterc2->Integral()))<<"%"<<endl;
  cout<<"Zss: s_bc > "<<s_bc_cut<<": pass="<<h_zmass_s_afterc3->Integral()<<", all = "<<h_zmass_s_afterc2->Integral()<<" -- "<<float(h_zmass_s_afterc3->Integral())*100/float(h_zmass_s_afterc2->Integral())<<"%"<<endl;
  cout<<"Zss: s_ud > "<<s_ud_cut<<": pass="<<h_zmass_s_afterc4->Integral()<<", all = "<<h_zmass_s_afterc3->Integral()<<" -- "<<float(h_zmass_s_afterc4->Integral())*100/float(h_zmass_s_afterc3->Integral())<<"%"<<endl;
  cout<<"Zuu: s_bc > "<<s_bc_cut<<": pass="<<h_zmass_u_afterc3->Integral()<<", all = "<<h_zmass_u_afterc2->Integral()<<" -- "<<float(h_zmass_u_afterc3->Integral())*100/float(h_zmass_u_afterc2->Integral())<<"%"<<endl;
  cout<<"Zuu: s_ud > "<<s_ud_cut<<": pass="<<h_zmass_u_afterc4->Integral()<<", all = "<<h_zmass_u_afterc3->Integral()<<" -- "<<float(h_zmass_u_afterc4->Integral())*100/float(h_zmass_u_afterc3->Integral())<<"%"<<endl;
  cout<<"Zdd: s_bc > "<<s_bc_cut<<": pass="<<h_zmass_d_afterc3->Integral()<<", all = "<<h_zmass_d_afterc2->Integral()<<" -- "<<float(h_zmass_d_afterc3->Integral())*100/float(h_zmass_d_afterc2->Integral())<<"%"<<endl;
  cout<<"Zdd: s_ud > "<<s_ud_cut<<": pass="<<h_zmass_d_afterc4->Integral()<<", all = "<<h_zmass_d_afterc3->Integral()<<" -- "<<float(h_zmass_d_afterc4->Integral())*100/float(h_zmass_d_afterc3->Integral())<<"%"<<endl;
  
  // MEASUREMENT
  // double eff1 = 0.3638; // efficience in step 1
  // double eff2 = 0.04349; // efficience in step 2
  // double d_eff1 = 0.01484; // d_eff/eff in step 1
  // double d_eff2 = 0.05507; // d_eff/eff in step 2
  // double eff = eff1*eff1*eff2*eff2;
 
  // double eff = sig_total/17026;
  // cout<<"eff = "<<eff<<endl; 

  // // BR measurement
  // double BR = sig_total/(sigma*eff*lum);
 
  // // BR error measurement
  // double dN = error/sig_total; // dN/N term
  // double dL = 0.0001; // dL/L = 10^-4, luminosity term
  // double dE = error/(eff*17026); // d_eff/eff term -------- UPDATE
  // double dsigma = 0/sigma; // d_sigma/sigma term (currently with d_sigma = 0)
 
  // double BR_error = BR*sqrt((dN*dN) + (dL*dL) + (dE*dE) + (dsigma*dsigma));

  // cout<<endl<<"Hear ye! Hear ye!"<<endl;
  // cout<<"Zss branching ratio is "<<BR<<" +- "<<BR_error<<endl;

  // cout<<"s jets: "<<isS_BC_S.size()<<endl;
  // cout<<"u jets: "<<isS_BC_U.size()<<endl;
  // cout<<"d jets: "<<isS_BC_D.size()<<endl;
  // cout<<"c jets: "<<isS_BC_C.size()<<endl;
  // cout<<"b jets: "<<isS_BC_B.size()<<endl;
  // cout<<"total jets: "<<isS_BC_S.size()+isS_BC_U.size()+isS_BC_D.size()+isS_BC_C.size()+isS_BC_B.size()<<endl;
  
  // cout<<"s jets: "<<isS_S.size()<<endl;
  // cout<<"u jets: "<<isS_U.size()<<endl;
  // cout<<"d jets: "<<isS_D.size()<<endl;
  // cout<<"c jets: "<<isS_C.size()<<endl;
  // cout<<"b jets: "<<isS_B.size()<<endl;
  // cout<<"total jets: "<<isS_S.size()+isS_U.size()+isS_D.size()+isS_C.size()+isS_B.size()<<endl;
  //
  
  //
  int b_color = TColor::GetColor("#332288");
  int c_color = TColor::GetColor("#44AA99");
  int s_color = TColor::GetColor("#117733");
  int u_color = TColor::GetColor("#AA4499");
  int d_color = TColor::GetColor("#882255");
  //
  string s_bc_legend = "s/(s+b+c) > "+s_bc_cut;
  string s_ud_legend = "s/(s+u+d) > "+s_ud_cut;
  //  
  // plot
  cout<<"plotting histograms now ..."<<endl;
  //
  TCanvas *c2 = new TCanvas("c2","FCC-ee Delphes Simulation",700,700);
  c2->SetLeftMargin(0.15);
  c2->SetRightMargin(0.05);
  c2->SetTopMargin(0.09);
  c2->SetBottomMargin(0.11);
  //
  h_zmass_s->GetXaxis()->SetTitle("m_{jj} [GeV]");
  h_zmass_s->GetXaxis()->SetTitleSize(0.045);
  //h_zmass_s->GetYaxis()->SetTitle("Events/0.7GeV");
  h_zmass_s->Draw("hist");

  TCanvas *c3 = new TCanvas("c3","FCC-ee Delphes Simulation",700,700);
  c3->SetLeftMargin(0.15);
  c3->SetRightMargin(0.05);
  c3->SetTopMargin(0.09);
  c3->SetBottomMargin(0.11);
  //
  h_zmass_b->GetXaxis()->SetTitle("m_{jj} [GeV]");
  h_zmass_b->GetXaxis()->SetTitleSize(0.045);
  //h_zmass_b->GetYaxis()->SetTitle("Events/0.7GeV");
  h_zmass_b->Draw("hist");

  TCanvas *c1 = new TCanvas("c1","FCC-ee Delphes Simulation",700,700);
  c1->SetLeftMargin(0.15);
  c1->SetRightMargin(0.05);
  c1->SetTopMargin(0.09);
  c1->SetBottomMargin(0.11);
  //
  h_zmass_d->GetXaxis()->SetTitle("m_{jj} [GeV]");
  h_zmass_d->GetXaxis()->SetTitleSize(0.045);
  //h_zmass_d->GetYaxis()->SetTitle("Events/0.7GeV");
  h_zmass_d->Draw("hist");
  
  TCanvas *c4 = new TCanvas("c4","FCC-ee Delphes Simulation",700,700);
  c4->SetLeftMargin(0.15);
  c4->SetRightMargin(0.05);
  c4->SetTopMargin(0.09);
  c4->SetBottomMargin(0.11);
  //
  h_zmass_s->SetFillColor(s_color);
  h_zmass_b->SetFillColor(b_color);
  h_zmass_c->SetFillColor(c_color);
  h_zmass_u->SetFillColor(u_color);
  h_zmass_d->SetFillColor(d_color);
  //
  THStack *hs4 = new THStack("hs4","");
  //gStyle->SetPalette(kOcean);
  hs4->Add(h_zmass_b);
  hs4->Add(h_zmass_c);
  hs4->Add(h_zmass_u);
  hs4->Add(h_zmass_d);
  hs4->Add(h_zmass_s);
  //hs4->Draw("pfc");
  hs4->Draw("hist");
  hs4->GetXaxis()->SetTitle("m_{jj} [GeV]");
  hs4->GetXaxis()->SetTitleSize(0.045);
  hs4->GetYaxis()->SetTitle("Yield (Events)");
  hs4->GetYaxis()->SetRangeUser(0., 530000.);
  hs4->Draw("hist");
  //  hs4->Draw("pfc");
  // TPaveLabel *t = new TPaveLabel(0.0, 0.9, 0.3, 1.0, "FCC-ee Simulation (Delphes)", "");
  // t->Draw();
  //hs4->GetYaxis()->SetRange(0,80);
  //c1->SetLogy();
  //
  TLatex* text4 = new TLatex();
  text4->SetNDC();
  text4->SetTextAlign(12);
  text4->SetTextFont(42);
  text4->SetTextSize(0.029);
  text4->DrawLatex(0.19, 0.9, "#bf{FCC-ee Simulation (Delphes)}");
  text4->DrawLatex(0.19, 0.86, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text4->DrawLatex(0.19, 0.82, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text4->DrawLatex(0.19, 0.78, luminosity.c_str());
  //
  auto legend4 = new TLegend(0.8,0.68,0.93,0.89);
  legend4->AddEntry(h_zmass_s,"Z #rightarrow s#bar{s}","f C");
  legend4->AddEntry(h_zmass_d,"Z #rightarrow d#bar{d}","f C");
  legend4->AddEntry(h_zmass_u,"Z #rightarrow u#bar{u}","f C");
  legend4->AddEntry(h_zmass_c,"Z #rightarrow c#bar{c}","f C");
  legend4->AddEntry(h_zmass_b,"Z #rightarrow b#bar{b}","f C");
  legend4->SetBorderSize(0);
  legend4->SetTextAlign(22);
  legend4->SetTextSize(0.029);
  legend4->Draw();
  //

  TCanvas *c5 = new TCanvas("c5","FCC-ee Delphes Simulation",700,700);
  c5->SetLeftMargin(0.15);
  c5->SetRightMargin(0.05);
  c5->SetTopMargin(0.09);
  c5->SetBottomMargin(0.11);
  //
  h_zmass_s_afterc2->SetFillColor(s_color);
  h_zmass_b_afterc2->SetFillColor(b_color);
  h_zmass_c_afterc2->SetFillColor(c_color);
  h_zmass_u_afterc2->SetFillColor(u_color);
  h_zmass_d_afterc2->SetFillColor(d_color);
  //
  THStack *hs5 = new THStack("hs5","");
  //gStyle->SetPalette(kOcean);
  hs5->Add(h_zmass_b_afterc2);
  hs5->Add(h_zmass_c_afterc2);
  hs5->Add(h_zmass_u_afterc2);
  hs5->Add(h_zmass_d_afterc2);
  hs5->Add(h_zmass_s_afterc2);
  //hs5->Draw("pfc");
  hs5->Draw("hist");
  hs5->GetXaxis()->SetTitle("m_{jj} [GeV]");
  hs5->GetXaxis()->SetTitleSize(0.045);
  hs5->GetYaxis()->SetTitle("Yield (Events)");
  hs5->GetYaxis()->SetRangeUser(0., 530000.);
  hs5->Draw("hist");
  //  hs5->Draw("pfc");
  // TPaveLabel *t = new TPaveLabel(0.0, 0.9, 0.3, 1.0, "FCC-ee Simulation (Delphes)", "");
  // t->Draw();
  //hs5->GetYaxis()->SetRange(0,80);
  //c1->SetLogy();
  //
  TLatex* text5 = new TLatex();
  text5->SetNDC();
  text5->SetTextAlign(12);
  text5->SetTextFont(42);
  text5->SetTextSize(0.029);
  text5->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text5->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text5->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text5->DrawLatex(0.19, 0.78, luminosity.c_str());
  text5->DrawLatex(0.19, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  //
  auto legend5 = new TLegend(0.8,0.68,0.93,0.89);
  legend5->AddEntry(h_zmass_s_afterc2,"Z #rightarrow s#bar{s}","f C");
  legend5->AddEntry(h_zmass_d_afterc2,"Z #rightarrow d#bar{d}","f C");
  legend5->AddEntry(h_zmass_u_afterc2,"Z #rightarrow u#bar{u}","f C");
  legend5->AddEntry(h_zmass_c_afterc2,"Z #rightarrow c#bar{c}","f C");
  legend5->AddEntry(h_zmass_b_afterc2,"Z #rightarrow b#bar{b}","f C");
  legend5->SetBorderSize(0);
  legend5->SetTextAlign(22);
  legend5->SetTextSize(0.029);
  legend5->Draw();
  //

  TCanvas *c6 = new TCanvas("c6","FCC-ee Delphes Simulation",700,700);
  c6->SetLeftMargin(0.15);
  c6->SetRightMargin(0.05);
  c6->SetTopMargin(0.09);
  c6->SetBottomMargin(0.11);
  //
  h_zmass_s_afterc3->SetFillColor(s_color);
  h_zmass_b_afterc3->SetFillColor(b_color);
  h_zmass_c_afterc3->SetFillColor(c_color);
  h_zmass_u_afterc3->SetFillColor(u_color);
  h_zmass_d_afterc3->SetFillColor(d_color);
  //
  THStack *hs6 = new THStack("hs6","");
  //gStyle->SetPalette(kOcean);
  hs6->Add(h_zmass_b_afterc3);
  hs6->Add(h_zmass_c_afterc3);
  hs6->Add(h_zmass_u_afterc3);
  hs6->Add(h_zmass_d_afterc3);
  hs6->Add(h_zmass_s_afterc3);
  //hs6->Draw("pfc");
  hs6->Draw("hist");
  hs6->GetXaxis()->SetTitle("m_{jj} [GeV]");
  hs6->GetXaxis()->SetTitleSize(0.045);
  hs6->GetYaxis()->SetTitle("Yield (Events)");
  hs6->GetYaxis()->SetRangeUser(0., 530000.);
  hs6->Draw("hist");
  //  hs6->Draw("pfc");
  // TPaveLabel *t = new TPaveLabel(0.0, 0.9, 0.3, 1.0, "FCC-ee Simulation (Delphes)", "");
  // t->Draw();
  //hs6->GetYaxis()->SetRange(0,80);
  //c1->SetLogy();
  //
  TLatex* text6 = new TLatex();
  text6->SetNDC();
  text6->SetTextAlign(12);
  text6->SetTextFont(42);
  text6->SetTextSize(0.029);
  text6->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text6->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text6->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text6->DrawLatex(0.19, 0.78, luminosity.c_str());
  text6->DrawLatex(0.19, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text6->DrawLatex(0.19, 0.7, s_bc_legend.c_str());
  //
  auto legend6 = new TLegend(0.8,0.68,0.93,0.89);
  legend6->AddEntry(h_zmass_s_afterc3,"Z #rightarrow s#bar{s}","f C");
  legend6->AddEntry(h_zmass_d_afterc3,"Z #rightarrow d#bar{d}","f C");
  legend6->AddEntry(h_zmass_u_afterc3,"Z #rightarrow u#bar{u}","f C");
  legend6->AddEntry(h_zmass_c_afterc3,"Z #rightarrow c#bar{c}","f C");
  legend6->AddEntry(h_zmass_b_afterc3,"Z #rightarrow b#bar{b}","f C");
  legend6->SetBorderSize(0);
  legend6->SetTextAlign(22);
  legend6->SetTextSize(0.029);
  legend6->Draw();
  //

  TCanvas *c7 = new TCanvas("c7","FCC-ee Delphes Simulation",700,700);
  c7->SetLeftMargin(0.15);
  c7->SetRightMargin(0.05);
  c7->SetTopMargin(0.09);
  c7->SetBottomMargin(0.11);
  //
  h_zmass_s_afterc4->SetFillColor(s_color);
  h_zmass_b_afterc4->SetFillColor(b_color);
  h_zmass_c_afterc4->SetFillColor(c_color);
  h_zmass_u_afterc4->SetFillColor(u_color);
  h_zmass_d_afterc4->SetFillColor(d_color);
  //
  THStack *hs7 = new THStack("hs7","");
  //gStyle->SetPalette(kOcean);
  hs7->Add(h_zmass_b_afterc4);
  hs7->Add(h_zmass_c_afterc4);
  hs7->Add(h_zmass_u_afterc4);
  hs7->Add(h_zmass_d_afterc4);
  hs7->Add(h_zmass_s_afterc4);
  //hs7->Draw("pfc");
  hs7->Draw("hist");
  hs7->GetXaxis()->SetTitle("m_{jj} [GeV]");
  hs7->GetXaxis()->SetTitleSize(0.045);
  hs7->GetYaxis()->SetTitle("Yield (Events)");
  hs7->GetYaxis()->SetRangeUser(0., 530000.);
  hs7->Draw("hist");
  //  hs7->Draw("pfc");
  // TPaveLabel *t = new TPaveLabel(0.0, 0.9, 0.3, 1.0, "FCC-ee Simulation (Delphes)", "");
  // t->Draw();
  //hs7->GetYaxis()->SetRange(0,80);
  //c1->SetLogy();
  //
  TLatex* text7 = new TLatex();
  text7->SetNDC();
  text7->SetTextAlign(12);
  text7->SetTextFont(42);
  text7->SetTextSize(0.029);
  text7->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text7->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text7->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text7->DrawLatex(0.19, 0.78, luminosity.c_str());
  text7->DrawLatex(0.19, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text7->DrawLatex(0.19, 0.70, s_bc_legend.c_str());
  text7->DrawLatex(0.19, 0.66, s_ud_legend.c_str());
  //
  auto legend7 = new TLegend(0.8,0.68,0.93,0.89);
  legend7->AddEntry(h_zmass_s_afterc4,"Z #rightarrow s#bar{s}","f C");
  legend7->AddEntry(h_zmass_d_afterc4,"Z #rightarrow d#bar{d}","f C");
  legend7->AddEntry(h_zmass_u_afterc4,"Z #rightarrow u#bar{u}","f C");
  legend7->AddEntry(h_zmass_c_afterc4,"Z #rightarrow c#bar{c}","f C");
  legend7->AddEntry(h_zmass_b_afterc4,"Z #rightarrow b#bar{b}","f C");
  legend7->SetBorderSize(0);
  legend7->SetTextAlign(22);
  legend7->SetTextSize(0.029);
  legend7->Draw();
  //

  cout<<"saving histograms"<<endl;
  // c2->Print("plots/z_ss_beforetag.pdf");
  // c2->Print("plots/z_ss_beforetag.png");
  // //
  // c3->Print("plots/z_bb_beforetag.pdf");
  // c3->Print("plots/z_bb_beforetag.png");
  // //
  // c1->Print("plots/z_dd_beforetag.pdf");
  // c1->Print("plots/z_dd_beforetag.png");
  // //
  // c4->Print("plots/z_peak_beforetag.pdf");
  // c4->Print("plots/z_peak_beforetag.png");
  //
  c5->Print("plots/z_peak_beforetag_afterc2.pdf");
  c5->Print("plots/z_peak_beforetag_afterc2.png");
  //
  string plotname6_pdf = "plots/z_peak_afterc3_WP"+to_string(WP)+".pdf";
  string plotname6_png = "plots/z_peak_afterc3_WP"+to_string(WP)+".png";
  c6->Print(plotname6_pdf.c_str());
  c6->Print(plotname6_png.c_str());
  //
  string plotname7_pdf = "plots/z_peak_afterc4_WP"+to_string(WP)+".pdf";
  string plotname7_png = "plots/z_peak_afterc4_WP"+to_string(WP)+".png";
  c7->Print(plotname7_pdf.c_str());
  c7->Print(plotname7_png.c_str());

  TString histfname;
  histfname = "hists_zpeak_WP"+to_string(WP)+".root";
  TFile *histFile = new TFile(histfname,"RECREATE");
  //
  h_zmass_b->Write();
  h_zmass_c->Write();
  h_zmass_u->Write();
  h_zmass_d->Write();
  h_zmass_s->Write();
  //
  h_zmass_b_afterc2->Write();
  h_zmass_c_afterc2->Write();
  h_zmass_u_afterc2->Write();
  h_zmass_d_afterc2->Write();
  h_zmass_s_afterc2->Write();
  //
  h_zmass_b_afterc3->Write();
  h_zmass_c_afterc3->Write();
  h_zmass_u_afterc3->Write();
  h_zmass_d_afterc3->Write();
  h_zmass_s_afterc3->Write();
  //
  h_zmass_b_afterc4->Write();
  h_zmass_c_afterc4->Write();
  h_zmass_u_afterc4->Write();
  h_zmass_d_afterc4->Write();
  h_zmass_s_afterc4->Write();
  //
  histFile->Close();
  cout<<"Histograms written to file and file closed"<<endl;

  // ###########################
  
  cout<<endl;
  return -1;
}
