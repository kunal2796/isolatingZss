// z-peak with untagged samples. before postprocessing
// files with 100k jets
//
// order in predictions score: b, c, s, u, d

// Cuts
// _c1 -> momentum cut
// _c2 -> theta cut
// _c3 -> tagging s vs bc
// _c4 -> tagging s vs ud

// Variables
// b_c1 -> b jets after momentum cut
// c_c1 -> c jets after momentum cut
// s_c1 -> s jets after momentum cut
// u_c1 -> u jets after momentum cut
// d_c1 -> d jets after momentum cut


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

float jet_p_cut = 20; // |p| > 20 GeV
float jet_cos_theta_cut = 0.97; // |cos(theta)| > 0.97

float s_bc_cut_10  = 0.148; // WP -> 10% mistag
float s_bc_cut_01  = 0.928; // WP -> 1% mistag
float s_bc_cut_001 = 0.984; // WP -> 0.1% mistag
  
int total_jets = 0;
int total_b_jets = 0, total_c_jets = 0, total_u_jets = 0, total_d_jets = 0, total_s_jets = 0, total_uds_jets =0;
int b_c1 = 0, c_c1 = 0, s_c1 = 0, u_c1 = 0, d_c1 = 0;
int b_c2 = 0, c_c2 = 0, s_c2 = 0, u_c2 = 0, d_c2 = 0;

// store variables
//
// vector<TLorentzVector> p4;
// vector<float> ievt;
// vector<float> isB_true, isC_true, isU_true, isD_true, isS_true; // truth flavour
//vector<float> isB, isC, isU, isD, isS;                          // tagged flavour
vector<float> isS_UD, isS_UD_B, isS_UD_C, isS_UD_U, isS_UD_D, isS_UD_S; // s/(s+u+d) for true flavours b,c,uds
vector<float> isS_BC, isS_BC_B, isS_BC_C, isS_BC_U, isS_BC_D, isS_BC_S; // s/(s+b+c) for true flavours b,c,uds

///////////////////////////////
TH1F* h_disc_s_B = new TH1F("h_disc_s_B","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_C = new TH1F("h_disc_s_C","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_U = new TH1F("h_disc_s_U","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_D = new TH1F("h_disc_s_D","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_S = new TH1F("h_disc_s_S","FCC-ee Delphes Simulation",500,0.,1.);
//
TH1F* h_disc_b_B = new TH1F("h_disc_b_B","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_b_C = new TH1F("h_disc_b_C","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_b_U = new TH1F("h_disc_b_U","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_b_D = new TH1F("h_disc_b_D","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_b_S = new TH1F("h_disc_b_S","FCC-ee Delphes Simulation",500,0.,1.);
//
TH1F* h_disc_c_B = new TH1F("h_disc_c_B","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_c_C = new TH1F("h_disc_c_C","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_c_U = new TH1F("h_disc_c_U","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_c_D = new TH1F("h_disc_c_D","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_c_S = new TH1F("h_disc_c_S","FCC-ee Delphes Simulation",500,0.,1.);
//
TH1F* h_disc_u_B = new TH1F("h_disc_u_B","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_u_C = new TH1F("h_disc_u_C","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_u_U = new TH1F("h_disc_u_U","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_u_D = new TH1F("h_disc_u_D","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_u_S = new TH1F("h_disc_u_S","FCC-ee Delphes Simulation",500,0.,1.);
//
TH1F* h_disc_d_B = new TH1F("h_disc_d_B","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_d_C = new TH1F("h_disc_d_C","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_d_U = new TH1F("h_disc_d_U","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_d_D = new TH1F("h_disc_d_D","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_d_S = new TH1F("h_disc_d_S","FCC-ee Delphes Simulation",500,0.,1.);
//
TH1F* h_disc_s_ud_B = new TH1F("h_disc_s_ud_B","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_C = new TH1F("h_disc_s_ud_C","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_U = new TH1F("h_disc_s_ud_U","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_D = new TH1F("h_disc_s_ud_D","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_S = new TH1F("h_disc_s_ud_S","FCC-ee Delphes Simulation",500,0.,1.);
//
TH1F* h_disc_s_bc_B = new TH1F("h_disc_s_bc_B","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_bc_C = new TH1F("h_disc_s_bc_C","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_bc_U = new TH1F("h_disc_s_bc_U","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_bc_D = new TH1F("h_disc_s_bc_D","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_bc_S = new TH1F("h_disc_s_bc_S","FCC-ee Delphes Simulation",500,0.,1.);
//
TH1F* h_disc_s_ud_B_afterc2 = new TH1F("h_disc_s_ud_B_afterc2","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_C_afterc2 = new TH1F("h_disc_s_ud_C_afterc2","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_U_afterc2 = new TH1F("h_disc_s_ud_U_afterc2","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_D_afterc2 = new TH1F("h_disc_s_ud_D_afterc2","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_S_afterc2 = new TH1F("h_disc_s_ud_S_afterc2","FCC-ee Delphes Simulation",500,0.,1.);
//
TH1F* h_disc_s_bc_B_afterc2 = new TH1F("h_disc_s_bc_B_afterc2","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_bc_C_afterc2 = new TH1F("h_disc_s_bc_C_afterc2","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_bc_U_afterc2 = new TH1F("h_disc_s_bc_U_afterc2","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_bc_D_afterc2 = new TH1F("h_disc_s_bc_D_afterc2","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_bc_S_afterc2 = new TH1F("h_disc_s_bc_S_afterc2","FCC-ee Delphes Simulation",500,0.,1.);
//
TH1F* h_disc_s_ud_B_afterc3_10 = new TH1F("h_disc_s_ud_B_afterc3_10","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_C_afterc3_10 = new TH1F("h_disc_s_ud_C_afterc3_10","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_U_afterc3_10 = new TH1F("h_disc_s_ud_U_afterc3_10","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_D_afterc3_10 = new TH1F("h_disc_s_ud_D_afterc3_10","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_S_afterc3_10 = new TH1F("h_disc_s_ud_S_afterc3_10","FCC-ee Delphes Simulation",500,0.,1.);
//
TH1F* h_disc_s_ud_B_afterc3_01 = new TH1F("h_disc_s_ud_B_afterc3_01","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_C_afterc3_01 = new TH1F("h_disc_s_ud_C_afterc3_01","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_U_afterc3_01 = new TH1F("h_disc_s_ud_U_afterc3_01","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_D_afterc3_01 = new TH1F("h_disc_s_ud_D_afterc3_01","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_S_afterc3_01 = new TH1F("h_disc_s_ud_S_afterc3_01","FCC-ee Delphes Simulation",500,0.,1.);
//
TH1F* h_disc_s_ud_B_afterc3_001 = new TH1F("h_disc_s_ud_B_afterc3_001","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_C_afterc3_001 = new TH1F("h_disc_s_ud_C_afterc3_001","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_U_afterc3_001 = new TH1F("h_disc_s_ud_U_afterc3_001","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_D_afterc3_001 = new TH1F("h_disc_s_ud_D_afterc3_001","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_s_ud_S_afterc3_001 = new TH1F("h_disc_s_ud_S_afterc3_001","FCC-ee Delphes Simulation",500,0.,1.);
//

void process_discriminants(string inputfile, int f)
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
  if(f%10 == 0) cout<<"Number of jets in "<<inputfile<<": "<<nJets<<endl;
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

  // jet loop
  //nJets = 10;
  // while(tree.Next())
  for(unsigned int evt=0; evt<nJets; evt++)
    //for(unsigned int evt=0; evt<5; evt++)
    {
      tree1->GetEntry(evt);
	  
      TLorentzVector p4_Ji(jetPx,jetPy,jetPz,jetE);

      // p4.push_back(p4_Ji);
      // //
      // //float new_i_evt = ((f+1)*1000000) + i_evt;
      // float new_i_evt = i_evt;
      // ievt.push_back(new_i_evt);
      // //
      // isB_true.push_back(true_flav[0]);
      // isC_true.push_back(true_flav[1]);
      // isU_true.push_back(true_flav[2]);
      // isD_true.push_back(true_flav[3]);
      // isS_true.push_back(true_flav[4]);
      // /*======================*/
      // cout<<flav[0]<<", "<<flav[1]<<", "<<flav[4]<<", "<<flav[2]<<", "<<flav[3]<<endl;
      // cout<<true_flav[0]<<", "<<true_flav[1]<<", "<<true_flav[4]<<", "<<true_flav[2]<<", "<<true_flav[3]<<endl;

      // define disciminants
      float s_ud = flav[2]/(flav[2]+flav[3]+flav[4]); // s vs ud
      float s_bc = flav[2]/(flav[0]+flav[1]+flav[2]); // s vs bc

      // isS_BC.push_back(s_bc);
      // isS_UD.push_back(s_ud);

      //
      if (true_flav[0] == 1)
	{
	  total_b_jets++;
	  h_disc_b_B->Fill(flav[0]);
	  h_disc_c_B->Fill(flav[1]);
	  h_disc_s_B->Fill(flav[2]);
	  h_disc_u_B->Fill(flav[3]);
	  h_disc_d_B->Fill(flav[4]);
	  h_disc_s_bc_B->Fill(s_bc);
	  h_disc_s_ud_B->Fill(s_ud);
	  // p cut - only doing here as all jets are b by definition
	  if(p4_Ji.P() > jet_p_cut)
	    {
	      b_c1++;
	      // theta cut
	      if(abs(TMath::Cos(p4_Ji.Theta())) < jet_cos_theta_cut)
		{
		  b_c2++;
		  //
		  h_disc_s_bc_B_afterc2->Fill(s_bc);
		  h_disc_s_ud_B_afterc2->Fill(s_ud);
		  if(s_bc > s_bc_cut_10) h_disc_s_ud_B_afterc3_10->Fill(s_ud);
		  if(s_bc > s_bc_cut_01) h_disc_s_ud_B_afterc3_01->Fill(s_ud);
		  if(s_bc > s_bc_cut_001) h_disc_s_ud_B_afterc3_001->Fill(s_ud);
		}
	    }
	}
      else if(true_flav[1] == 1)
	{
	  total_c_jets++;
	  h_disc_b_C->Fill(flav[0]);
	  h_disc_c_C->Fill(flav[1]);
	  h_disc_s_C->Fill(flav[2]);
	  h_disc_u_C->Fill(flav[3]);
	  h_disc_d_C->Fill(flav[4]);
	  h_disc_s_bc_C->Fill(s_bc);
	  h_disc_s_ud_C->Fill(s_ud);
	  // p cut
	  if(p4_Ji.P() > jet_p_cut)
	    {
	      c_c1++;
	      // theta cut
	      if(abs(TMath::Cos(p4_Ji.Theta())) < jet_cos_theta_cut)
		{
		  c_c2++;
		  //
		  h_disc_s_bc_C_afterc2->Fill(s_bc);
		  h_disc_s_ud_C_afterc2->Fill(s_ud);
		  if(s_bc > s_bc_cut_10) h_disc_s_ud_C_afterc3_10->Fill(s_ud);
		  if(s_bc > s_bc_cut_01) h_disc_s_ud_C_afterc3_01->Fill(s_ud);
		  if(s_bc > s_bc_cut_001) h_disc_s_ud_C_afterc3_001->Fill(s_ud);
		}
	    }
	}
      else if(true_flav[2] == 1)
	{
	  total_s_jets++;
	  h_disc_b_S->Fill(flav[0]);
	  h_disc_c_S->Fill(flav[1]);
	  h_disc_s_S->Fill(flav[2]);
	  h_disc_u_S->Fill(flav[3]);
	  h_disc_d_S->Fill(flav[4]);
	  h_disc_s_bc_S->Fill(s_bc);
	  h_disc_s_ud_S->Fill(s_ud);
	  // p cut
	  if(p4_Ji.P() > jet_p_cut)
	    {
	      s_c1++;
	      // theta cut
	      if(abs(TMath::Cos(p4_Ji.Theta())) < jet_cos_theta_cut)
		{
		  s_c2++;
		  //
		  h_disc_s_bc_S_afterc2->Fill(s_bc);
		  h_disc_s_ud_S_afterc2->Fill(s_ud);
		  if(s_bc > s_bc_cut_10) h_disc_s_ud_S_afterc3_10->Fill(s_ud);
		  if(s_bc > s_bc_cut_01) h_disc_s_ud_S_afterc3_01->Fill(s_ud);
		  if(s_bc > s_bc_cut_001) h_disc_s_ud_S_afterc3_001->Fill(s_ud);
		}
	    }
	}
      else if(true_flav[3] == 1)
	{
	  total_u_jets++;
	  h_disc_b_U->Fill(flav[0]);
	  h_disc_c_U->Fill(flav[1]);
	  h_disc_s_U->Fill(flav[2]);
	  h_disc_u_U->Fill(flav[3]);
	  h_disc_d_U->Fill(flav[4]);
	  h_disc_s_bc_U->Fill(s_bc);
	  h_disc_s_ud_U->Fill(s_ud);
	  // p cut
	  if(p4_Ji.P() > jet_p_cut)
	    {
	      u_c1++;
	      // theta cut
	      if(abs(TMath::Cos(p4_Ji.Theta())) < jet_cos_theta_cut)
		{
		  u_c2++;
		  //
		  h_disc_s_bc_U_afterc2->Fill(s_bc);
		  h_disc_s_ud_U_afterc2->Fill(s_ud);
		  if(s_bc > s_bc_cut_10) h_disc_s_ud_U_afterc3_10->Fill(s_ud);
		  if(s_bc > s_bc_cut_01) h_disc_s_ud_U_afterc3_01->Fill(s_ud);
		  if(s_bc > s_bc_cut_001) h_disc_s_ud_U_afterc3_001->Fill(s_ud);
		}
	    }
	}
      else if(true_flav[4] == 1)
	{
	  total_d_jets++;
	  h_disc_b_D->Fill(flav[0]);
	  h_disc_c_D->Fill(flav[1]);
	  h_disc_s_D->Fill(flav[2]);
	  h_disc_u_D->Fill(flav[3]);
	  h_disc_d_D->Fill(flav[4]);
	  h_disc_s_bc_D->Fill(s_bc);
	  h_disc_s_ud_D->Fill(s_ud);
	  // p cut
	  if(p4_Ji.P() > jet_p_cut)
	    {
	      d_c1++;
	      // theta cut
	      if(abs(TMath::Cos(p4_Ji.Theta())) < jet_cos_theta_cut)
		{
		  d_c2++;
		  //
		  h_disc_s_bc_D_afterc2->Fill(s_bc);
		  h_disc_s_ud_D_afterc2->Fill(s_ud);
		  if(s_bc > s_bc_cut_10) h_disc_s_ud_D_afterc3_10->Fill(s_ud);
		  if(s_bc > s_bc_cut_01) h_disc_s_ud_D_afterc3_01->Fill(s_ud);
		  if(s_bc > s_bc_cut_001) h_disc_s_ud_D_afterc3_001->Fill(s_ud);
		}
	    }
	}
      //
      
      //evt++;

      // if((evt+1)%25000==0)
      // 	{
      // 	  cout<<evt+1<<" jets processed"<<endl;
      // 	  cout<<"====================="<<endl<<endl;
      // 	}
    }
  
  file->Close();
  if(f%10 == 0)
    {
      cout<<inputfile<<" closed"<<endl;
      cout<<"====================="<<endl<<endl;
    }
}

int main()
{
  // Read files in loop
  for(int f = 11; f < 100; f++)
    //for(int f = 0; f < 1; f++)
    {
      //string inputfile = "evaluated_files/raw_predictions_"+to_string(f)+".root";
      string inputfile = "/pnfs/iihe/fcc/store/user/eploerer/post_inference/02_06_23/p8_ee_Zbb_ecm91/raw_predictions_p8_ee_Zbb_ecm91_"+to_string(f)+".root";
      process_discriminants(inputfile, f);
    }

  cout<<"After running on Zbb files"<<endl;
  cout<<"Total jets (b, c, u, d, s): "<<total_b_jets<<", "<<total_c_jets<<", "<<total_u_jets<<", "<<total_d_jets<<", "<<total_s_jets<<endl;

  for(int f = 11; f < 100; f++)
    //for(int f = 0; f < 1; f++)
    {
      //string inputfile = "evaluated_files/raw_predictions_"+to_string(f)+".root";
      string inputfile = "/pnfs/iihe/fcc/store/user/eploerer/post_inference/02_06_23/p8_ee_Zcc_ecm91/raw_predictions_p8_ee_Zcc_ecm91_"+to_string(f)+".root";
      process_discriminants(inputfile, f);
    }

  cout<<"After running on Zcc files"<<endl;
  cout<<"Total jets (b, c, u, d, s): "<<total_b_jets<<", "<<total_c_jets<<", "<<total_u_jets<<", "<<total_d_jets<<", "<<total_s_jets<<endl;

  for(int f = 33; f < 300; f++)
    //for(int f = 0; f < 1; f++)
    {
      //string inputfile = "evaluated_files/raw_predictions_"+to_string(f)+".root";
      string inputfile = "/pnfs/iihe/fcc/store/user/eploerer/post_inference/02_06_23/p8_ee_Zuds_ecm91/raw_predictions_p8_ee_Zuds_ecm91_"+to_string(f)+".root";
      process_discriminants(inputfile, f);
    }

  cout<<"total jets: "<<total_jets<<endl<<endl;

  //
  cout<<endl<<"CUT FLOW"<<endl;
  cout<<endl<<"Zbb"<<endl;
  cout<<"jet |p| > 20: pass="<<b_c1<<", all = "<<total_b_jets<<" -- "<<float(b_c1)*100/float(total_b_jets)<<"%"<<endl;
  cout<<"abs(cos(theta)) > 0.97: pass="<<b_c2<<", all = "<<b_c1<<" -- "<<float(b_c2)*100/float(b_c1)<<"%"<<endl;
  //
  cout<<endl<<"Zcc"<<endl;
  cout<<"jet |p| > 20: pass="<<c_c1<<", all = "<<total_c_jets<<" -- "<<float(c_c1)*100/float(total_c_jets)<<"%"<<endl;
  cout<<"abs(cos(theta)) > 0.97: pass="<<c_c2<<", all = "<<c_c1<<" -- "<<float(c_c2)*100/float(c_c1)<<"%"<<endl;
  //
  cout<<endl<<"Zuds"<<endl;
  cout<<"jet |p| > 20: pass="<<s_c1+u_c1+d_c1<<", all= "<<total_s_jets+total_u_jets+total_d_jets<<" -- "<<(float(s_c1+u_c1+d_c1))*100/(float(total_s_jets+total_u_jets+total_d_jets))<<"%"<<endl;
  cout<<"abs(cos(theta)) > 0.97: pass="<<s_c2+u_c2+d_c2<<", all= "<<s_c1+u_c1+d_c1<<" -- "<<(float(s_c2+u_c2+d_c2))*100/(float(s_c1+u_c1+d_c1))<<"%"<<endl;
  cout<<"ss: pass="<<s_c2<<", all= "<<s_c2+u_c2+d_c2<<" -- "<<float(s_c2)*100/(float(s_c2+u_c2+d_c2))<<"%"<<endl;
  cout<<"uu: pass="<<u_c2<<", all= "<<s_c2+u_c2+d_c2<<" -- "<<float(u_c2)*100/(float(s_c2+u_c2+d_c2))<<"%"<<endl;
  cout<<"dd: pass="<<d_c2<<", all= "<<s_c2+u_c2+d_c2<<" -- "<<float(d_c2)*100/(float(s_c2+u_c2+d_c2))<<"%"<<endl;
  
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

  float chosen_lumi = 125000; // fb-1
  // float scale_factor = 150000/lum; // CAUTION: instead of using a common factor, scale every flavour properly
  // cout<<endl<<"Scaling by a factor of "<<scale_factor<<" to get the luminosity of "<<chosen_lumi<<" fb^-1"<<endl;
  //luminosity = "#int L = "+to_string(chosen_lumi)+" fb^{-1}";
  luminosity = "#int L = 125 ab^{-1}";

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
  h_disc_s_B->Scale(scale_factor_b);
  h_disc_s_C->Scale(scale_factor_c);
  h_disc_s_U->Scale(scale_factor_u);
  h_disc_s_D->Scale(scale_factor_d);
  h_disc_s_S->Scale(scale_factor_s);
  //
  h_disc_b_B->Scale(scale_factor_b);
  h_disc_b_C->Scale(scale_factor_c);
  h_disc_b_U->Scale(scale_factor_u);
  h_disc_b_D->Scale(scale_factor_d);
  h_disc_b_S->Scale(scale_factor_s);
  //
  h_disc_c_B->Scale(scale_factor_b);
  h_disc_c_C->Scale(scale_factor_c);
  h_disc_c_U->Scale(scale_factor_u);
  h_disc_c_D->Scale(scale_factor_d);
  h_disc_c_S->Scale(scale_factor_s);
  //
  h_disc_u_B->Scale(scale_factor_b);
  h_disc_u_C->Scale(scale_factor_c);
  h_disc_u_U->Scale(scale_factor_u);
  h_disc_u_D->Scale(scale_factor_d);
  h_disc_u_S->Scale(scale_factor_s);
  //
  h_disc_d_B->Scale(scale_factor_b);
  h_disc_d_C->Scale(scale_factor_c);
  h_disc_d_U->Scale(scale_factor_u);
  h_disc_d_D->Scale(scale_factor_d);
  h_disc_d_S->Scale(scale_factor_s);
  //
  h_disc_s_bc_B->Scale(scale_factor_b);
  h_disc_s_bc_C->Scale(scale_factor_c);
  h_disc_s_bc_U->Scale(scale_factor_u);
  h_disc_s_bc_D->Scale(scale_factor_d);
  h_disc_s_bc_S->Scale(scale_factor_s);
  //
  h_disc_s_ud_B->Scale(scale_factor_b);
  h_disc_s_ud_C->Scale(scale_factor_c);
  h_disc_s_ud_U->Scale(scale_factor_u);
  h_disc_s_ud_D->Scale(scale_factor_d);
  h_disc_s_ud_S->Scale(scale_factor_s);
  //
  h_disc_s_bc_B_afterc2->Scale(scale_factor_b);
  h_disc_s_bc_C_afterc2->Scale(scale_factor_c);
  h_disc_s_bc_U_afterc2->Scale(scale_factor_u);
  h_disc_s_bc_D_afterc2->Scale(scale_factor_d);
  h_disc_s_bc_S_afterc2->Scale(scale_factor_s);
  //
  h_disc_s_ud_B_afterc2->Scale(scale_factor_b);
  h_disc_s_ud_C_afterc2->Scale(scale_factor_c);
  h_disc_s_ud_U_afterc2->Scale(scale_factor_u);
  h_disc_s_ud_D_afterc2->Scale(scale_factor_d);
  h_disc_s_ud_S_afterc2->Scale(scale_factor_s);
  //
  h_disc_s_ud_B_afterc3_10->Scale(scale_factor_b);
  h_disc_s_ud_C_afterc3_10->Scale(scale_factor_c);
  h_disc_s_ud_U_afterc3_10->Scale(scale_factor_u);
  h_disc_s_ud_D_afterc3_10->Scale(scale_factor_d);
  h_disc_s_ud_S_afterc3_10->Scale(scale_factor_s);
  //
  h_disc_s_ud_B_afterc3_01->Scale(scale_factor_b);
  h_disc_s_ud_C_afterc3_01->Scale(scale_factor_c);
  h_disc_s_ud_U_afterc3_01->Scale(scale_factor_u);
  h_disc_s_ud_D_afterc3_01->Scale(scale_factor_d);
  h_disc_s_ud_S_afterc3_01->Scale(scale_factor_s);
  //
  h_disc_s_ud_B_afterc3_001->Scale(scale_factor_b);
  h_disc_s_ud_C_afterc3_001->Scale(scale_factor_c);
  h_disc_s_ud_U_afterc3_001->Scale(scale_factor_u);
  h_disc_s_ud_D_afterc3_001->Scale(scale_factor_d);
  h_disc_s_ud_S_afterc3_001->Scale(scale_factor_s);

  //
  int nbins = h_disc_s_bc_S_afterc2->GetNbinsX();
  //
  // -------- s vs bc -------- //
  //
  double d_total_sig=0;
  double total_sig=h_disc_s_bc_S_afterc2->IntegralAndError(1,nbins,d_total_sig);   // total s-jet entries and the error
  double total_bkg=h_disc_s_bc_B_afterc2->Integral(1,nbins) + h_disc_s_bc_C->Integral(1,nbins);   // bc bkg-jet entries
  //
  double x_axis[nbins];
  double x_roc[nbins], y_roc[nbins];
  double x_roc_err[nbins];
  //
  cout<<"########################################"<<endl;
  cout<<"#############  s V bc  #################"<<endl;
  cout<<"########################################"<<endl;
  cout<<"##   eff      mistag    disctriminant ##"<<endl;
  //
  for(unsigned int h=1; h<nbins+1; h++)
    {
      double sig=0, bkg=0;
      double d_sig=0;
      sig = h_disc_s_bc_S_afterc2->IntegralAndError(h,nbins,d_sig);
      bkg = h_disc_s_bc_B_afterc2->Integral(h,nbins) + h_disc_s_bc_C_afterc2->Integral(h,nbins);
      x_axis[h-1] = h_disc_s_bc_S_afterc2->GetBinLowEdge(h);
      //
      x_roc[h-1] = sig/total_sig;
      y_roc[h-1] = bkg/total_bkg;
      //
      x_roc_err[h-1] = sqrt((d_sig*d_sig/(sig*sig)) + (d_total_sig*d_total_sig/(total_sig*total_sig))); // d_eff/eff
      //
      if(y_roc[h-1]<0.101 && y_roc[h-1]>0.099) cout<<"## "<<x_roc[h-1]<<"+-"<<x_roc_err[h-1]<<" "<<y_roc[h-1]<<"      "<<x_axis[h-1]<<"      ##"<<endl;
      if(y_roc[h-1]<0.011 && y_roc[h-1]>0.009) cout<<"## "<<x_roc[h-1]<<"+-"<<x_roc_err[h-1]<<" "<<y_roc[h-1]<<"      "<<x_axis[h-1]<<"      ##"<<endl;
      if(y_roc[h-1]<0.0015 && y_roc[h-1]>0.0008) cout<<"## "<<x_roc[h-1]<<"+-"<<x_roc_err[h-1]<<" "<<y_roc[h-1]<<"      "<<x_axis[h-1]<<"      ##"<<endl;
    }
  cout<<"########################################"<<endl;

  //

  nbins = h_disc_s_ud_S_afterc3_10->GetNbinsX();
  //
  // -------- s vs ud -------- //
  //
  // double d_total_sig2=0;
  // double total_sig2=h_disc_s_ud_S_afterc3_10->IntegralAndError(1,nbins,d_total_sig2);   // total s-jet entries
  // double total_bkg2=h_disc_s_ud_U_afterc3_10->Integral(1,nbins) + h_disc_s_ud_D_afterc3_10->Integral(1,nbins);   // ud bkg-jet entries
  // //
  // double x_axis2[nbins];
  // double x_roc2[nbins], y_roc2[nbins];
  // double x_roc2_err[nbins];
  // //
  // double y_sigbkg[nbins];      // sig/bkg
  // double y_sigbkg_sqrt[nbins]; // sig/sqrt(bkg)
  // //
  // cout<<"########################################"<<endl;
  // cout<<"#############  s V ud (10% bc)##############"<<endl;
  // cout<<"########################################"<<endl;
  // cout<<"##   eff      mistag    disctriminant ##"<<endl;
  // //
  // for(unsigned int h=1; h<nbins+1; h++)
  //   {
  //     double sig=0, bkg=0;
  //     double d_sig=0;
  //     sig = h_disc_s_ud_S_afterc3_10->IntegralAndError(h,nbins,d_sig);
  //     bkg = h_disc_s_ud_U_afterc3_10->Integral(h,nbins) + h_disc_s_ud_D_afterc3_10->Integral(h,nbins);
  //     x_axis2[h-1] = h_disc_s_ud_S_afterc3_10->GetBinLowEdge(h);
  //     //
  //     if(bkg>0)
  // 	{
  // 	  y_sigbkg[h-1]      = sig/bkg;
  // 	  y_sigbkg_sqrt[h-1] = sig/sqrt(bkg);
  // 	}
  //     //
  //     x_roc2[h-1] = sig/total_sig2;
  //     y_roc2[h-1] = bkg/total_bkg2;
  //     //
  //     x_roc2_err[h-1] = sqrt((d_sig*d_sig/(sig*sig)) + (d_total_sig2*d_total_sig2/(total_sig2*total_sig2))); // d_eff/eff
  //     //
  //     if(y_roc2[h-1]<0.101 && y_roc2[h-1]>0.095) cout<<"## "<<x_roc2[h-1]<<"+-"<<x_roc2_err[h-1]<<" "<<y_roc2[h-1]<<"      "<<x_axis2[h-1]<<"      ##"<<endl;
  //     if(y_roc2[h-1]<0.011 && y_roc2[h-1]>0.009) cout<<"## "<<x_roc2[h-1]<<"+-"<<x_roc2_err[h-1]<<" "<<y_roc2[h-1]<<"      "<<x_axis2[h-1]<<"      ##"<<endl;
  //     if(y_roc2[h-1]<0.002 && y_roc2[h-1]>0.0007) cout<<"## "<<x_roc2[h-1]<<"+-"<<x_roc2_err[h-1]<<" "<<y_roc2[h-1]<<"      "<<x_axis2[h-1]<<"      ##"<<endl;
  //   }
  // cout<<"########################################"<<endl;

  //
  // double d_total_sig2=0;
  // double total_sig2=h_disc_s_ud_S_afterc3_01->IntegralAndError(1,nbins,d_total_sig2);   // total s-jet entries
  // double total_bkg2=h_disc_s_ud_U_afterc3_01->Integral(1,nbins) + h_disc_s_ud_D_afterc3_01->Integral(1,nbins);   // ud bkg-jet entries
  // //
  // double x_axis2[nbins];
  // double x_roc2[nbins], y_roc2[nbins];
  // double x_roc2_err[nbins];
  // //
  // double y_sigbkg[nbins];      // sig/bkg
  // double y_sigbkg_sqrt[nbins]; // sig/sqrt(bkg)
  // //
  // cout<<"########################################"<<endl;
  // cout<<"#############  s V ud (1% bc)##############"<<endl;
  // cout<<"########################################"<<endl;
  // cout<<"##   eff      mistag    disctriminant ##"<<endl;
  // //
  // for(unsigned int h=1; h<nbins+1; h++)
  //   {
  //     double sig=0, bkg=0;
  //     double d_sig=0;
  //     sig = h_disc_s_ud_S_afterc3_01->IntegralAndError(h,nbins,d_sig);
  //     bkg = h_disc_s_ud_U_afterc3_01->Integral(h,nbins) + h_disc_s_ud_D_afterc3_01->Integral(h,nbins);
  //     x_axis2[h-1] = h_disc_s_ud_S_afterc3_01->GetBinLowEdge(h);
  //     //
  //     if(bkg>0)
  // 	{
  // 	  y_sigbkg[h-1]      = sig/bkg;
  // 	  y_sigbkg_sqrt[h-1] = sig/sqrt(bkg);
  // 	}
  //     //
  //     x_roc2[h-1] = sig/total_sig2;
  //     y_roc2[h-1] = bkg/total_bkg2;
  //     //
  //     x_roc2_err[h-1] = sqrt((d_sig*d_sig/(sig*sig)) + (d_total_sig2*d_total_sig2/(total_sig2*total_sig2))); // d_eff/eff
  //     //
  //     if(y_roc2[h-1]<0.101 && y_roc2[h-1]>0.095) cout<<"## "<<x_roc2[h-1]<<"+-"<<x_roc2_err[h-1]<<" "<<y_roc2[h-1]<<"      "<<x_axis2[h-1]<<"      ##"<<endl;
  //     if(y_roc2[h-1]<0.011 && y_roc2[h-1]>0.009) cout<<"## "<<x_roc2[h-1]<<"+-"<<x_roc2_err[h-1]<<" "<<y_roc2[h-1]<<"      "<<x_axis2[h-1]<<"      ##"<<endl;
  //     if(y_roc2[h-1]<0.002 && y_roc2[h-1]>0.0007) cout<<"## "<<x_roc2[h-1]<<"+-"<<x_roc2_err[h-1]<<" "<<y_roc2[h-1]<<"      "<<x_axis2[h-1]<<"      ##"<<endl;
  //   }
  // cout<<"########################################"<<endl;

  //
  double d_total_sig2=0;
  double total_sig2=h_disc_s_ud_S_afterc3_001->IntegralAndError(1,nbins,d_total_sig2);   // total s-jet entries
  double total_bkg2=h_disc_s_ud_U_afterc3_001->Integral(1,nbins) + h_disc_s_ud_D_afterc3_001->Integral(1,nbins);   // ud bkg-jet entries
  //
  double x_axis2[nbins];
  double x_roc2[nbins], y_roc2[nbins];
  double x_roc2_err[nbins];
  //
  double y_sigbkg[nbins];      // sig/bkg
  double y_sigbkg_sqrt[nbins]; // sig/sqrt(bkg)
  //
  cout<<"########################################"<<endl;
  cout<<"#############  s V ud (0.1% bc)##############"<<endl;
  cout<<"########################################"<<endl;
  cout<<"##   eff      mistag    disctriminant ##"<<endl;
  //
  for(unsigned int h=1; h<nbins+1; h++)
    {
      double sig=0, bkg=0;
      double d_sig=0;
      sig = h_disc_s_ud_S_afterc3_001->IntegralAndError(h,nbins,d_sig);
      bkg = h_disc_s_ud_U_afterc3_001->Integral(h,nbins) + h_disc_s_ud_D_afterc3_001->Integral(h,nbins);
      x_axis2[h-1] = h_disc_s_ud_S_afterc3_001->GetBinLowEdge(h);
      //
      if(bkg>0)
	{
	  y_sigbkg[h-1]      = sig/bkg;
	  y_sigbkg_sqrt[h-1] = sig/sqrt(bkg);
	}
      //
      x_roc2[h-1] = sig/total_sig2;
      y_roc2[h-1] = bkg/total_bkg2;
      //
      x_roc2_err[h-1] = sqrt((d_sig*d_sig/(sig*sig)) + (d_total_sig2*d_total_sig2/(total_sig2*total_sig2))); // d_eff/eff
      //
      if(y_roc2[h-1]<0.101 && y_roc2[h-1]>0.095) cout<<"## "<<x_roc2[h-1]<<"+-"<<x_roc2_err[h-1]<<" "<<y_roc2[h-1]<<"      "<<x_axis2[h-1]<<"      ##"<<endl;
      if(y_roc2[h-1]<0.011 && y_roc2[h-1]>0.009) cout<<"## "<<x_roc2[h-1]<<"+-"<<x_roc2_err[h-1]<<" "<<y_roc2[h-1]<<"      "<<x_axis2[h-1]<<"      ##"<<endl;
      if(y_roc2[h-1]<0.002 && y_roc2[h-1]>0.0007) cout<<"## "<<x_roc2[h-1]<<"+-"<<x_roc2_err[h-1]<<" "<<y_roc2[h-1]<<"      "<<x_axis2[h-1]<<"      ##"<<endl;
    }
  cout<<"########################################"<<endl;

  
  //
  // int b_color = TColor::GetColor("#332288");
  // int c_color = TColor::GetColor("#44AA99");
  // int s_color = TColor::GetColor("#117733");
  // int u_color = TColor::GetColor("#AA4499");
  // int d_color = TColor::GetColor("#882255");
  int b_color = TColor::GetColor("#5790FC");
  int c_color = TColor::GetColor("#F89C20");
  int s_color = TColor::GetColor("#E42539");
  int u_color = TColor::GetColor("#964A8B");
  int d_color = TColor::GetColor("#9C9CA1");
  //
  
  // plot
  cout<<"plotting histograms now ..."<<endl;
  //
  TCanvas *c3 = new TCanvas("c3","",700,700);
  c3->SetLeftMargin(0.15);
  c3->SetRightMargin(0.05);
  c3->SetTopMargin(0.09);
  c3->SetBottomMargin(0.11);
  THStack *hs3 = new THStack("hs3","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_s_ud_S->SetFillColor(s_color);
  h_disc_s_ud_B->SetFillColor(b_color);
  h_disc_s_ud_C->SetFillColor(c_color);
  h_disc_s_ud_U->SetFillColor(u_color);
  h_disc_s_ud_D->SetFillColor(d_color);
  //
  // h_disc_s_ud_S->SetLineColor(s_color);
  // h_disc_s_ud_B->SetLineColor(b_color);
  // h_disc_s_ud_C->SetLineColor(c_color);
  // h_disc_s_ud_U->SetLineColor(u_color);
  // h_disc_s_ud_D->SetLineColor(d_color);
  // //
  // h_disc_s_ud_S->SetLineWidth(3);
  // h_disc_s_ud_B->SetLineWidth(3);
  // h_disc_s_ud_C->SetLineWidth(3);
  // h_disc_s_ud_U->SetLineWidth(3);
  // h_disc_s_ud_D->SetLineWidth(3);
  //
  hs3->Add(h_disc_s_ud_B);
  hs3->Add(h_disc_s_ud_C);
  hs3->Add(h_disc_s_ud_U);
  hs3->Add(h_disc_s_ud_D);
  hs3->Add(h_disc_s_ud_S);
  hs3->Draw("hist");
  //hs3->GetXaxis()->SetTitle("s/(s+u+d) after 1^{st} cut");
  hs3->GetXaxis()->SetTitle("s/(s+u+d)");
  hs3->GetXaxis()->SetTitleSize(0.045);
  hs3->GetYaxis()->SetTitle("jets/0.02");
  hs3->GetYaxis()->SetTitleSize(0.045);
  hs3->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  //hs3->GetYaxis()->SetRangeUser(0., 27000.);   // for regular scale
  hs3->Draw("hist");
  // auto legend3 = new TLegend(0.16,0.69,0.27,0.89);
  // //legend1->SetHeader("FCC-ee Simulation (Delphes)","C"); // "C" to center the header
  // TLegendEntry *le3 = legend3->AddEntry("","FCC-ee Simulation (Delphes)",""); // "C" to center the header
  // legend3->AddEntry("","e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV",""); //
  // legend3->AddEntry("","\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2",""); //
  // legend3->AddEntry("",luminosity.c_str(),""); //
  // legend3->SetBorderSize(0);
  // legend3->SetTextAlign(12);
  // legend3->SetTextFont(42);
  // legend3->SetTextSize(0.029);
  // le3->SetTextFont(62);
  // legend3->Draw();
  //
  auto legend31 = new TLegend(0.8,0.68,0.93,0.89);
  legend31->AddEntry(h_disc_s_ud_S,"s-jets","f C");
  legend31->AddEntry(h_disc_s_ud_D,"d-jets","f C");
  legend31->AddEntry(h_disc_s_ud_U,"u-jets","f C");
  legend31->AddEntry(h_disc_s_ud_C,"c-jets","f C");
  legend31->AddEntry(h_disc_s_ud_B,"b-jets","f C");
  //legend31->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legend31->SetBorderSize(0);
  legend31->SetTextAlign(22);
  legend31->SetTextSize(0.029);
  legend31->Draw();
  //

  TCanvas *c4 = new TCanvas("c4","",700,700);
  c4->SetLeftMargin(0.15);
  c4->SetRightMargin(0.05);
  c4->SetTopMargin(0.09);
  c4->SetBottomMargin(0.11);
  THStack *hs4 = new THStack("hs4","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_s_bc_S->SetFillColor(s_color);
  h_disc_s_bc_B->SetFillColor(b_color);
  h_disc_s_bc_C->SetFillColor(c_color);
  h_disc_s_bc_U->SetFillColor(u_color);
  h_disc_s_bc_D->SetFillColor(d_color);
  //
  // h_disc_s_bc_S->SetLineColor(s_color);
  // h_disc_s_bc_B->SetLineColor(b_color);
  // h_disc_s_bc_C->SetLineColor(c_color);
  // h_disc_s_bc_U->SetLineColor(u_color);
  // h_disc_s_bc_D->SetLineColor(d_color);
  // //
  // h_disc_s_bc_S->SetLineWidth(3);
  // h_disc_s_bc_B->SetLineWidth(3);
  // h_disc_s_bc_C->SetLineWidth(3);
  // h_disc_s_bc_U->SetLineWidth(3);
  // h_disc_s_bc_D->SetLineWidth(3);
  //
  hs4->Add(h_disc_s_bc_B);
  hs4->Add(h_disc_s_bc_C);
  hs4->Add(h_disc_s_bc_U);
  hs4->Add(h_disc_s_bc_D);
  hs4->Add(h_disc_s_bc_S);
  hs4->Draw("hist");
  hs4->GetXaxis()->SetTitle("s/(s+b+c)");
  hs4->GetXaxis()->SetTitleSize(0.045);
  hs4->GetYaxis()->SetTitle("jets/0.02");
  hs4->GetYaxis()->SetTitleSize(0.045);
  hs4->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  //hs4->GetYaxis()->SetRangeUser(0., 27000.);   // for regular scale
  hs4->Draw("hist");
  //
  auto legend4 = new TLegend(0.19,0.69,0.3,0.89);
  //legend4->SetHeader("FCC-ee Simulation (Delphes)","C"); // "C" to center the header
  TLegendEntry *le4 = legend4->AddEntry("","FCC-ee Simulation (Delphes)",""); // "C" to center the header
  legend4->AddEntry("","e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV",""); //
  legend4->AddEntry("","\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2",""); //
  legend4->AddEntry("",luminosity.c_str(),""); //
  legend4->SetBorderSize(0);
  legend4->SetTextAlign(12);
  legend4->SetTextFont(42);
  legend4->SetTextSize(0.029);
  le4->SetTextFont(62);
  legend4->Draw();
  //
  auto legend41 = new TLegend(0.72,0.68,0.85,0.89);
  legend41->AddEntry(h_disc_s_bc_S,"s-jets","f C");
  legend41->AddEntry(h_disc_s_bc_D,"d-jets","f C");
  legend41->AddEntry(h_disc_s_bc_U,"u-jets","f C");
  legend41->AddEntry(h_disc_s_bc_C,"c-jets","f C");
  legend41->AddEntry(h_disc_s_bc_B,"b-jets","f C");
  //legend41->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legend41->SetBorderSize(0);
  legend41->SetTextAlign(22);
  legend41->SetTextSize(0.029);
  legend41->Draw();
  //

  TCanvas *c6 = new TCanvas("c6","",700,700);
  gPad->SetGrid();
  auto g6 = new TGraph(nbins,x_roc2,y_roc2);
  //g6->SetTitle("s V ud (s/(s+u+d)) after 1^{st} cut;Signal Efficiency (#epsilon_{s});Background Efficiency (#epsilon_{ud})");
  g6->SetTitle("s V ud (s/(s+u+d));Signal Efficiency (#epsilon_{s});Background Efficiency (#epsilon_{ud})");
  g6->Draw("AC");  //

  TCanvas *c7 = new TCanvas("c7","",700,700);
  gPad->SetGrid();
  auto g7 = new TGraph(nbins,x_roc,y_roc);
  g7->SetTitle("s V bc (s/(s+b+c));Signal Efficiency (#epsilon_{s});Background Efficiency (#epsilon_{bc})");
  g7->Draw("AC");  //

  // TCanvas *c8 = new TCanvas("c8","",700,700);
  // gPad->SetGrid();
  // auto g8 = new TGraph(nbins,x_axis2,y_sigbkg);
  // //g8->SetTitle("s V ud (s/(s+u+d)) after 1^{st} cut;Cut #frac{s}{s+u+d};Sig (s) / Bkg (ud)");
  // g8->SetTitle("s V ud (s/(s+u+d));Cut #frac{s}{s+u+d};Sig (s) / Bkg (ud)");
  // g8->Draw("AC");  //
  // c8->Print("plots/sig_bkg_s_ud.pdf");
  // c8->Print("plots/sig_bkg_s_ud.png");

  // TCanvas *c9 = new TCanvas("c9","",700,700);
  // gPad->SetGrid();
  // auto g9 = new TGraph(nbins,x_axis2,y_sigbkg_sqrt);
  // //g9->SetTitle("s V ud (s/(s+u+d)) after 1^{st} cut;Cut #frac{s}{s+u+d};Sig (s) / #sqrt{Bkg} (ud)");
  // g9->SetTitle("s V ud (s/(s+u+d));Cut #frac{s}{s+u+d};Sig (s) / #sqrt{Bkg} (ud)");
  // g9->Draw("AC");  //
  // c9->Print("plots/sig_bkgsqrt_s_ud.pdf");
  // c9->Print("plots/sig_bkgsqrt_s_ud.png");

  TCanvas *c0_s = new TCanvas("c0_s","",900,700);
  c0_s->SetLeftMargin(0.15);
  c0_s->SetRightMargin(0.05);
  c0_s->SetTopMargin(0.09);
  c0_s->SetBottomMargin(0.11);
  THStack *hs0_s = new THStack("hs0_s","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_s_S->SetFillColor(s_color);
  h_disc_s_B->SetFillColor(b_color);
  h_disc_s_C->SetFillColor(c_color);
  h_disc_s_U->SetFillColor(u_color);
  h_disc_s_D->SetFillColor(d_color);
  //
  // h_disc_s_S->SetLineColor(s_color);
  // h_disc_s_B->SetLineColor(b_color);
  // h_disc_s_C->SetLineColor(c_color);
  // h_disc_s_U->SetLineColor(u_color);
  // h_disc_s_D->SetLineColor(d_color);
  // //
  // h_disc_s_S->SetLineWidth(3);
  // h_disc_s_B->SetLineWidth(3);
  // h_disc_s_C->SetLineWidth(3);
  // h_disc_s_U->SetLineWidth(3);
  // h_disc_s_D->SetLineWidth(3);
  //
  hs0_s->Add(h_disc_s_B);
  hs0_s->Add(h_disc_s_C);
  hs0_s->Add(h_disc_s_U);
  hs0_s->Add(h_disc_s_D);
  hs0_s->Add(h_disc_s_S);
  hs0_s->Draw("hist");
  //hs0_s->GetXaxis()->SetTitle("s/(s+u+d) after 1^{st} cut");
  hs0_s->GetXaxis()->SetTitle("strange score");
  hs0_s->GetXaxis()->SetTitleSize(0.045);
  hs0_s->GetYaxis()->SetTitle("jets/0.02");
  hs0_s->GetYaxis()->SetTitleSize(0.045);
  //  hs0_s->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  hs0_s->SetMinimum(1e8);
  hs0_s->SetMaximum(4e13);
  hs0_s->Draw("hist");
  //
  TLatex* text0_s = new TLatex();
  text0_s->SetNDC();
  text0_s->SetTextAlign(12);
  text0_s->SetTextFont(42);
  text0_s->SetTextSize(0.029);
  text0_s->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text0_s->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text0_s->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  // text0_s->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97"); didn't apply this cut
  //
  auto legen_s = new TLegend(0.8,0.68,0.93,0.89);
  legen_s->AddEntry(h_disc_s_S,"s-jets","f C");
  legen_s->AddEntry(h_disc_s_D,"d-jets","f C");
  legen_s->AddEntry(h_disc_s_U,"u-jets","f C");
  legen_s->AddEntry(h_disc_s_C,"c-jets","f C");
  legen_s->AddEntry(h_disc_s_B,"b-jets","f C");
  //legen_s->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legen_s->SetBorderSize(0);
  legen_s->SetTextAlign(22);
  legen_s->SetTextSize(0.029);
  legen_s->Draw();

  TCanvas *c0_b = new TCanvas("c0_b","",900,700);
  c0_b->SetLeftMargin(0.15);
  c0_b->SetRightMargin(0.05);
  c0_b->SetTopMargin(0.09);
  c0_b->SetBottomMargin(0.11);
  THStack *hs0_b = new THStack("hs0_b","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_b_S->SetFillColor(s_color);
  h_disc_b_B->SetFillColor(b_color);
  h_disc_b_C->SetFillColor(c_color);
  h_disc_b_U->SetFillColor(u_color);
  h_disc_b_D->SetFillColor(d_color);
  //
  // h_disc_s_S->SetLineColor(s_color);
  // h_disc_s_B->SetLineColor(b_color);
  // h_disc_s_C->SetLineColor(c_color);
  // h_disc_s_U->SetLineColor(u_color);
  // h_disc_s_D->SetLineColor(d_color);
  // //
  // h_disc_s_S->SetLineWidth(3);
  // h_disc_s_B->SetLineWidth(3);
  // h_disc_s_C->SetLineWidth(3);
  // h_disc_s_U->SetLineWidth(3);
  // h_disc_s_D->SetLineWidth(3);
  //
  hs0_b->Add(h_disc_b_C);
  hs0_b->Add(h_disc_b_S);
  hs0_b->Add(h_disc_b_U);
  hs0_b->Add(h_disc_b_D);
  hs0_b->Add(h_disc_b_B);
  hs0_b->Draw("hist");
  //hs0_b->GetXaxis()->SetTitle("s/(s+u+d) after 1^{st} cut");
  hs0_b->GetXaxis()->SetTitle("bottom score");
  hs0_b->GetXaxis()->SetTitleSize(0.045);
  hs0_b->GetYaxis()->SetTitle("jets/0.02");
  hs0_b->GetYaxis()->SetTitleSize(0.045);
  //  hs0_b->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  hs0_b->SetMinimum(1e8);
  hs0_b->SetMaximum(4e13);
  hs0_b->Draw("hist");
  //
  TLatex* text0_b = new TLatex();
  text0_b->SetNDC();
  text0_b->SetTextAlign(12);
  text0_b->SetTextFont(42);
  text0_b->SetTextSize(0.029);
  text0_b->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text0_b->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text0_b->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  // text0_b->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  //
  auto legen_b = new TLegend(0.8,0.68,0.93,0.89);
  legen_b->AddEntry(h_disc_b_B,"b-jets","f C");
  legen_b->AddEntry(h_disc_b_D,"d-jets","f C");
  legen_b->AddEntry(h_disc_b_U,"u-jets","f C");
  legen_b->AddEntry(h_disc_b_S,"s-jets","f C");
  legen_b->AddEntry(h_disc_b_C,"c-jets","f C");
  //legen_b->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legen_b->SetBorderSize(0);
  legen_b->SetTextAlign(22);
  legen_b->SetTextSize(0.029);
  legen_b->Draw();

  TCanvas *c0_c = new TCanvas("c0_c","",900,700);
  c0_c->SetLeftMargin(0.15);
  c0_c->SetRightMargin(0.05);
  c0_c->SetTopMargin(0.09);
  c0_c->SetBottomMargin(0.11);
  THStack *hs0_c = new THStack("hs0_c","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_c_S->SetFillColor(s_color);
  h_disc_c_B->SetFillColor(b_color);
  h_disc_c_C->SetFillColor(c_color);
  h_disc_c_U->SetFillColor(u_color);
  h_disc_c_D->SetFillColor(d_color);
  //
  // h_disc_s_S->SetLineColor(s_color);
  // h_disc_s_B->SetLineColor(b_color);
  // h_disc_s_C->SetLineColor(c_color);
  // h_disc_s_U->SetLineColor(u_color);
  // h_disc_s_D->SetLineColor(d_color);
  // //
  // h_disc_s_S->SetLineWidth(3);
  // h_disc_s_B->SetLineWidth(3);
  // h_disc_s_C->SetLineWidth(3);
  // h_disc_s_U->SetLineWidth(3);
  // h_disc_s_D->SetLineWidth(3);
  //
  hs0_c->Add(h_disc_c_B);
  hs0_c->Add(h_disc_c_S);
  hs0_c->Add(h_disc_c_U);
  hs0_c->Add(h_disc_c_D);
  hs0_c->Add(h_disc_c_C);
  hs0_c->Draw("hist");
  //hs0_c->GetXaxis()->SetTitle("s/(s+u+d) after 1^{st} cut");
  hs0_c->GetXaxis()->SetTitle("charm score");
  hs0_c->GetXaxis()->SetTitleSize(0.045);
  hs0_c->GetYaxis()->SetTitle("jets/0.02");
  hs0_c->GetYaxis()->SetTitleSize(0.045);
  //  hs0_c->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  hs0_c->SetMinimum(1e8);
  hs0_c->SetMaximum(4e13);
  hs0_c->Draw("hist");
  //
  TLatex* text0_c = new TLatex();
  text0_c->SetNDC();
  text0_c->SetTextAlign(12);
  text0_c->SetTextFont(42);
  text0_c->SetTextSize(0.029);
  text0_c->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text0_c->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text0_c->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  // text0_c->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  //
  auto legen_c = new TLegend(0.8,0.68,0.93,0.89);
  legen_c->AddEntry(h_disc_c_C,"c-jets","f C");
  legen_c->AddEntry(h_disc_c_D,"d-jets","f C");
  legen_c->AddEntry(h_disc_c_U,"u-jets","f C");
  legen_c->AddEntry(h_disc_c_S,"s-jets","f C");
  legen_c->AddEntry(h_disc_c_B,"b-jets","f C");
  //legen_c->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legen_c->SetBorderSize(0);
  legen_c->SetTextAlign(22);
  legen_c->SetTextSize(0.029);
  legen_c->Draw();

  TCanvas *c0_u = new TCanvas("c0_u","",900,700);
  c0_u->SetLeftMargin(0.15);
  c0_u->SetRightMargin(0.05);
  c0_u->SetTopMargin(0.09);
  c0_u->SetBottomMargin(0.11);
  THStack *hs0_u = new THStack("hs0_u","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_u_S->SetFillColor(s_color);
  h_disc_u_B->SetFillColor(b_color);
  h_disc_u_C->SetFillColor(c_color);
  h_disc_u_U->SetFillColor(u_color);
  h_disc_u_D->SetFillColor(d_color);
  //
  // h_disc_s_S->SetLineColor(s_color);
  // h_disc_s_B->SetLineColor(b_color);
  // h_disc_s_C->SetLineColor(c_color);
  // h_disc_s_U->SetLineColor(u_color);
  // h_disc_s_D->SetLineColor(d_color);
  // //
  // h_disc_s_S->SetLineWidth(3);
  // h_disc_s_B->SetLineWidth(3);
  // h_disc_s_C->SetLineWidth(3);
  // h_disc_s_U->SetLineWidth(3);
  // h_disc_s_D->SetLineWidth(3);
  //
  hs0_u->Add(h_disc_u_B);
  hs0_u->Add(h_disc_u_C);
  hs0_u->Add(h_disc_u_S);
  hs0_u->Add(h_disc_u_D);
  hs0_u->Add(h_disc_u_U);
  hs0_u->Draw("hist");
  //hs0_u->GetXaxis()->SetTitle("s/(s+u+d) after 1^{st} cut");
  hs0_u->GetXaxis()->SetTitle("up score");
  hs0_u->GetXaxis()->SetTitleSize(0.045);
  hs0_u->GetYaxis()->SetTitle("jets/0.02");
  hs0_u->GetYaxis()->SetTitleSize(0.045);
  //  hs0_u->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  hs0_u->SetMinimum(1e8);
  hs0_u->SetMaximum(4e13);
  hs0_u->Draw("hist");
  //
  TLatex* text0_u = new TLatex();
  text0_u->SetNDC();
  text0_u->SetTextAlign(12);
  text0_u->SetTextFont(42);
  text0_u->SetTextSize(0.029);
  text0_u->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text0_u->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text0_u->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  // text0_u->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  //
  auto legen_u = new TLegend(0.8,0.68,0.93,0.89);
  legen_u->AddEntry(h_disc_u_U,"u-jets","f C");
  legen_u->AddEntry(h_disc_u_D,"d-jets","f C");
  legen_u->AddEntry(h_disc_u_S,"s-jets","f C");
  legen_u->AddEntry(h_disc_u_C,"c-jets","f C");
  legen_u->AddEntry(h_disc_u_B,"b-jets","f C");
  //legen_u->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legen_u->SetBorderSize(0);
  legen_u->SetTextAlign(22);
  legen_u->SetTextSize(0.029);
  legen_u->Draw();

  TCanvas *c0_d = new TCanvas("c0_d","",900,700);
  c0_d->SetLeftMargin(0.15);
  c0_d->SetRightMargin(0.05);
  c0_d->SetTopMargin(0.09);
  c0_d->SetBottomMargin(0.11);
  THStack *hs0_d = new THStack("hs0_d","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_d_S->SetFillColor(s_color);
  h_disc_d_B->SetFillColor(b_color);
  h_disc_d_C->SetFillColor(c_color);
  h_disc_d_U->SetFillColor(u_color);
  h_disc_d_D->SetFillColor(d_color);
  //
  // h_disc_s_S->SetLineColor(s_color);
  // h_disc_s_B->SetLineColor(b_color);
  // h_disc_s_C->SetLineColor(c_color);
  // h_disc_s_U->SetLineColor(u_color);
  // h_disc_s_D->SetLineColor(d_color);
  // //
  // h_disc_s_S->SetLineWidth(3);
  // h_disc_s_B->SetLineWidth(3);
  // h_disc_s_C->SetLineWidth(3);
  // h_disc_s_U->SetLineWidth(3);
  // h_disc_s_D->SetLineWidth(3);
  //
  hs0_d->Add(h_disc_d_B);
  hs0_d->Add(h_disc_d_C);
  hs0_d->Add(h_disc_d_S);
  hs0_d->Add(h_disc_d_U);
  hs0_d->Add(h_disc_d_D);
  hs0_d->Draw("hist");
  //hs0_d->GetXaxis()->SetTitle("s/(s+u+d) after 1^{st} cut");
  hs0_d->GetXaxis()->SetTitle("down score");
  hs0_d->GetXaxis()->SetTitleSize(0.045);
  hs0_d->GetYaxis()->SetTitle("jets/0.02");
  hs0_d->GetYaxis()->SetTitleSize(0.045);
  //  hs0_d->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  hs0_d->SetMinimum(1e8);
  hs0_d->SetMaximum(4e13);
  hs0_d->Draw("hist");
  //
  TLatex* tect0_d = new TLatex();
  tect0_d->SetNDC();
  tect0_d->SetTextAlign(12);
  tect0_d->SetTextFont(42);
  tect0_d->SetTextSize(0.029);
  tect0_d->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  tect0_d->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  tect0_d->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  // tect0_d->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  //
  auto legen_d = new TLegend(0.8,0.68,0.93,0.89);
  legen_d->AddEntry(h_disc_d_D,"d-jets","f C");
  legen_d->AddEntry(h_disc_d_U,"u-jets","f C");
  legen_d->AddEntry(h_disc_d_S,"s-jets","f C");
  legen_d->AddEntry(h_disc_d_C,"c-jets","f C");
  legen_d->AddEntry(h_disc_d_B,"b-jets","f C");
  //legen_d->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legen_d->SetBorderSize(0);
  legen_d->SetTextAlign(22);
  legen_d->SetTextSize(0.029);
  legen_d->Draw();

  // TCanvas *c2 = new TCanvas("c2","FCC-ee Delphes Simulation",700,700);
  // c2->SetLeftMargin(0.15);
  // c2->SetRightMargin(0.05);
  // c2->SetTopMargin(0.09);
  // c2->SetBottomMargin(0.11);
  // //
  // h_zmass_s_step1->SetFillColor(s_color);
  // h_zmass_b_step1->SetFillColor(b_color);
  // h_zmass_c_step1->SetFillColor(c_color);
  // h_zmass_u_step1->SetFillColor(u_color);
  // h_zmass_d_step1->SetFillColor(d_color);
  // //
  // THStack *hs2 = new THStack("hs2","");
  // //gStyle->SetPalette(kOcean);
  // hs2->Add(h_zmass_b_step1);
  // hs2->Add(h_zmass_c_step1);
  // hs2->Add(h_zmass_u_step1);
  // hs2->Add(h_zmass_d_step1);
  // hs2->Add(h_zmass_s_step1);
  // //hs2->Add(h_zmass_0);
  // hs2->Draw("pfc");
  // hs2->GetXaxis()->SetTitle("m_{jj} [GeV]");
  // hs2->GetXaxis()->SetTitleSize(0.045);
  // hs2->GetYaxis()->SetTitle("Events/0.7GeV");
  // //hs2->GetYaxis()->SetRangeUser(0., 530000.);
  // hs2->Draw("pfc");
  // //
  // auto legend2 = new TLegend(0.11,0.69,0.2,0.89);
  // //legend1->SetHeader("FCC-ee Simulation (Delphes)","C"); // "C" to center the header
  // TLegendEntry *le2 = legend2->AddEntry("","FCC-ee Simulation (Delphes)",""); // "C" to center the header
  // legend2->AddEntry("","e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV",""); //
  // legend2->AddEntry("","\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2",""); //
  // legend2->AddEntry("",luminosity.c_str(),""); //
  // legend2->SetBorderSize(0);
  // legend2->SetTextAlign(12);
  // legend2->SetTextFont(42);
  // legend2->SetTextSize(0.029);
  // le2->SetTextFont(62);
  // legend2->Draw();
  // //
  // auto legend12 = new TLegend(0.73,0.69,0.89,0.88);
  // legend12->AddEntry(h_zmass_s_step1,"Z #rightarrow s#bar{s}","f C");
  // legend12->AddEntry(h_zmass_d_step1,"Z #rightarrow d#bar{d}","f C");
  // legend12->AddEntry(h_zmass_u_step1,"Z #rightarrow u#bar{u}","f C");
  // legend12->AddEntry(h_zmass_c_step1,"Z #rightarrow c#bar{c}","f C");
  // legend12->AddEntry(h_zmass_b_step1,"Z #rightarrow b#bar{b}","f C");
  // //legend12->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  // legend12->SetBorderSize(0);
  // legend12->SetTextAlign(22);
  // legend12->SetTextSize(0.029);
  // legend12->Draw();
  // //
  // //c2->Print("z_peak_beforetag.pdf"); // change name from step2 to step 1
  // c2->Print("z_peak_aftertag_seqCut_step1.pdf"); // change name from step2 to step 1
  // //c2->Print("z_peak_aftertag_seqCut_step2.png"); //  while plotting only step1

  // ###########################

  // double total = h_zmass_s_step1->Integral(1,100)+h_zmass_b_step1->Integral(1,100)+h_zmass_c_step1->Integral(1,100)+h_zmass_u_step1->Integral(1,100)+h_zmass_d_step1->Integral(1,100);
  // double bkg_total = h_zmass_b_step1->Integral(1,100)+h_zmass_c_step1->Integral(1,100)+h_zmass_u_step1->Integral(1,100)+h_zmass_d_step1->Integral(1,100);
  // double sig_total = total-bkg_total;
  // //
  // double error_total = sqrt(total);
  // double error_bkg = sqrt(bkg_total);
  // double error = sqrt(error_total*error_total + error_bkg*error_bkg); //signal error
  // cout<<"error for s entries (step 2): "<<error<<endl;
  // cout<<"total of s entries (step 2): "<<sig_total<<endl;

  // ###########################

  //
  // h_zmass_b_step1->Write();
  // h_zmass_c_step1->Write();
  // h_zmass_u_step1->Write();
  // h_zmass_d_step1->Write();
  // h_zmass_s_step1->Write();
  //
  //h_i_event->Write();
  //
  // histFile->Close();
  // cout<<"Histograms written to file and file closed"<<endl;

  // AFTER MOMENTUM AND THETA CUTS
  TCanvas *c1 = new TCanvas("c1","",900,700);
  c1->SetLeftMargin(0.15);
  c1->SetRightMargin(0.05);
  c1->SetTopMargin(0.09);
  c1->SetBottomMargin(0.11);
  THStack *hs1 = new THStack("hs1","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_s_ud_S_afterc2->SetFillColor(s_color);
  h_disc_s_ud_B_afterc2->SetFillColor(b_color);
  h_disc_s_ud_C_afterc2->SetFillColor(c_color);
  h_disc_s_ud_U_afterc2->SetFillColor(u_color);
  h_disc_s_ud_D_afterc2->SetFillColor(d_color);
  //
  hs1->Add(h_disc_s_ud_B_afterc2);
  hs1->Add(h_disc_s_ud_C_afterc2);
  hs1->Add(h_disc_s_ud_U_afterc2);
  hs1->Add(h_disc_s_ud_D_afterc2);
  hs1->Add(h_disc_s_ud_S_afterc2);
  hs1->Draw("hist");
  //hs1->GetXaxis()->SetTitle("s/(s+u+d) after 1^{st} cut");
  hs1->GetXaxis()->SetTitle("s/(s+u+d)");
  hs1->GetXaxis()->SetTitleSize(0.045);
  hs1->GetYaxis()->SetTitle("jets/0.02");
  hs1->GetYaxis()->SetTitleSize(0.045);
  hs1->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  //hs1->GetYaxis()->SetRangeUser(0., 27000.);   // for regular scale
  hs1->Draw("hist");
  //
  // auto legend1 = new TLegend(0.16,0.69,0.27,0.89);
  // //legend1->SetHeader("FCC-ee Simulation (Delphes)","C"); // "C" to center the header
  // TLegendEntry *le1 = legend1->AddEntry("","FCC-ee Simulation (Delphes)",""); // "C" to center the header
  // legend1->AddEntry("","e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV",""); //
  // legend1->AddEntry("","\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2",""); //
  // legend1->AddEntry("",luminosity.c_str(),""); //
  // legend1->AddEntry("","|p| > 20 GeV, abs(cos(#theta)) < 0.97",""); //
  // legend1->SetBorderSize(0);
  // legend1->SetTextAlign(12);
  // legend1->SetTextFont(42);
  // legend1->SetTextSize(0.029);
  // le1->SetTextFont(62);
  // legend1->Draw();
  //
  auto legend11 = new TLegend(0.8,0.68,0.93,0.89);
  legend11->AddEntry(h_disc_s_ud_S_afterc2,"s-jets","f C");
  legend11->AddEntry(h_disc_s_ud_D_afterc2,"d-jets","f C");
  legend11->AddEntry(h_disc_s_ud_U_afterc2,"u-jets","f C");
  legend11->AddEntry(h_disc_s_ud_C_afterc2,"c-jets","f C");
  legend11->AddEntry(h_disc_s_ud_B_afterc2,"b-jets","f C");
  //legend11->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legend11->SetBorderSize(0);
  legend11->SetTextAlign(22);
  legend11->SetTextSize(0.029);
  legend11->Draw();
  

  TCanvas *c2 = new TCanvas("c2","",900,700);
  c2->SetLeftMargin(0.15);
  c2->SetRightMargin(0.05);
  c2->SetTopMargin(0.09);
  c2->SetBottomMargin(0.11);
  THStack *hs2 = new THStack("hs2","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_s_bc_S_afterc2->SetFillColor(s_color);
  h_disc_s_bc_B_afterc2->SetFillColor(b_color);
  h_disc_s_bc_C_afterc2->SetFillColor(c_color);
  h_disc_s_bc_U_afterc2->SetFillColor(u_color);
  h_disc_s_bc_D_afterc2->SetFillColor(d_color);
  //
  hs2->Add(h_disc_s_bc_B_afterc2);
  hs2->Add(h_disc_s_bc_C_afterc2);
  hs2->Add(h_disc_s_bc_U_afterc2);
  hs2->Add(h_disc_s_bc_D_afterc2);
  hs2->Add(h_disc_s_bc_S_afterc2);
  hs2->Draw("hist");
  hs2->GetXaxis()->SetTitle("s/(s+b+c)");
  hs2->GetXaxis()->SetTitleSize(0.045);
  hs2->GetYaxis()->SetTitle("jets/0.02");
  hs2->GetYaxis()->SetTitleSize(0.045);
  hs2->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  //hs2->GetYaxis()->SetRangeUser(0., 27000.);   // for regular scale
  hs2->Draw("hist");
  //
  auto legend2 = new TLegend(0.19,0.69,0.3,0.89);
  //legend2->SetHeader("FCC-ee Simulation (Delphes)","C"); // "C" to center the header
  TLegendEntry *le2 = legend2->AddEntry("","FCC-ee Simulation (Delphes)",""); // "C" to center the header
  legend2->AddEntry("","e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV",""); //
  legend2->AddEntry("","\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2",""); //
  legend2->AddEntry("",luminosity.c_str(),""); //
  legend2->AddEntry("","|p| > 20 GeV, abs(cos(#theta)) < 0.97",""); //
  legend2->SetBorderSize(0);
  legend2->SetTextAlign(12);
  legend2->SetTextFont(42);
  legend2->SetTextSize(0.029);
  le2->SetTextFont(62);
  legend2->Draw();
  //
  auto legend21 = new TLegend(0.72,0.68,0.85,0.89);
  legend21->AddEntry(h_disc_s_bc_S_afterc2,"s-jets","f C");
  legend21->AddEntry(h_disc_s_bc_D_afterc2,"d-jets","f C");
  legend21->AddEntry(h_disc_s_bc_U_afterc2,"u-jets","f C");
  legend21->AddEntry(h_disc_s_bc_C_afterc2,"c-jets","f C");
  legend21->AddEntry(h_disc_s_bc_B_afterc2,"b-jets","f C");
  //legend21->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legend21->SetBorderSize(0);
  legend21->SetTextAlign(22);
  legend21->SetTextSize(0.029);
  legend21->Draw();


  TCanvas *c10 = new TCanvas("c10","",900,700);
  c10->SetLeftMargin(0.15);
  c10->SetRightMargin(0.05);
  c10->SetTopMargin(0.09);
  c10->SetBottomMargin(0.11);
  THStack *hs10 = new THStack("hs10","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_s_ud_S_afterc3_10->SetFillColor(s_color);
  h_disc_s_ud_B_afterc3_10->SetFillColor(b_color);
  h_disc_s_ud_C_afterc3_10->SetFillColor(c_color);
  h_disc_s_ud_U_afterc3_10->SetFillColor(u_color);
  h_disc_s_ud_D_afterc3_10->SetFillColor(d_color);
  //
  hs10->Add(h_disc_s_ud_B_afterc3_10);
  hs10->Add(h_disc_s_ud_C_afterc3_10);
  hs10->Add(h_disc_s_ud_U_afterc3_10);
  hs10->Add(h_disc_s_ud_D_afterc3_10);
  hs10->Add(h_disc_s_ud_S_afterc3_10);
  hs10->Draw("hist");
  hs10->GetXaxis()->SetTitle("s/(s+b+c)");
  hs10->GetXaxis()->SetTitleSize(0.045);
  hs10->GetYaxis()->SetTitle("jets/0.02");
  hs10->GetYaxis()->SetTitleSize(0.045);
  hs10->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  //hs10->GetYaxis()->SetRangeUser(0., 27000.);   // for regular scale
  hs10->Draw("hist");
  //
  // auto legend10 = new TLegend(0.19,0.62,0.3,0.89);
  // //legend10->SetHeader("FCC-ee Simulation (Delphes)","C"); // "C" to center the header
  // TLegendEntry *le10 = legend10->AddEntry("","FCC-ee Simulation (Delphes)",""); // "C" to center the header
  // legend10->AddEntry("","e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV",""); //
  // legend10->AddEntry("","\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2",""); //
  // legend10->AddEntry("",luminosity.c_str(),""); //
  // legend10->AddEntry("","|p| > 20 GeV, abs(cos(#theta)) < 0.97",""); //
  // legend10->AddEntry("","s_bc > 0.314",""); //
  // legend10->SetBorderSize(0);
  // legend10->SetTextAlign(12);
  // legend10->SetTextFont(42);
  // legend10->SetTextSize(0.029);
  // le10->SetTextFont(62);
  // legend10->Draw();
  // //
  TLatex* text10 = new TLatex();
  text10->SetNDC();
  text10->SetTextAlign(12);
  text10->SetTextFont(42);
  text10->SetTextSize(0.029);
  text10->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text10->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text10->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text10->DrawLatex(0.19, 0.78, luminosity.c_str());
  text10->DrawLatex(0.19, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text10->DrawLatex(0.19, 0.7, "#bf{WP}: ");
  text10->DrawLatex(0.25, 0.7, "#it{s} vs #it{bc} (10% mistag)");
  //
  auto legend101 = new TLegend(0.72,0.68,0.85,0.89);
  legend101->AddEntry(h_disc_s_ud_S_afterc3_10,"s-jets","f C");
  legend101->AddEntry(h_disc_s_ud_D_afterc3_10,"d-jets","f C");
  legend101->AddEntry(h_disc_s_ud_U_afterc3_10,"u-jets","f C");
  legend101->AddEntry(h_disc_s_ud_C_afterc3_10,"c-jets","f C");
  legend101->AddEntry(h_disc_s_ud_B_afterc3_10,"b-jets","f C");
  //legend101->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legend101->SetBorderSize(0);
  legend101->SetTextAlign(22);
  legend101->SetTextSize(0.029);
  legend101->Draw();


  TCanvas *c12 = new TCanvas("c12","",900,700);
  c12->SetLeftMargin(0.15);
  c12->SetRightMargin(0.05);
  c12->SetTopMargin(0.09);
  c12->SetBottomMargin(0.11);
  THStack *hs12 = new THStack("hs12","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_s_ud_S_afterc3_01->SetFillColor(s_color);
  h_disc_s_ud_B_afterc3_01->SetFillColor(b_color);
  h_disc_s_ud_C_afterc3_01->SetFillColor(c_color);
  h_disc_s_ud_U_afterc3_01->SetFillColor(u_color);
  h_disc_s_ud_D_afterc3_01->SetFillColor(d_color);
  //
  hs12->Add(h_disc_s_ud_B_afterc3_01);
  hs12->Add(h_disc_s_ud_C_afterc3_01);
  hs12->Add(h_disc_s_ud_U_afterc3_01);
  hs12->Add(h_disc_s_ud_D_afterc3_01);
  hs12->Add(h_disc_s_ud_S_afterc3_01);
  hs12->Draw("hist");
  hs12->GetXaxis()->SetTitle("s/(s+b+c)");
  hs12->GetXaxis()->SetTitleSize(0.045);
  hs12->GetYaxis()->SetTitle("jets/0.02");
  hs12->GetYaxis()->SetTitleSize(0.045);
  hs12->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  //hs12->GetYaxis()->SetRangeUser(0., 27000.);   // for regular scale
  hs12->Draw("hist");
  //
  // auto legend12 = new TLegend(0.19,0.62,0.3,0.89);
  // //legend12->SetHeader("FCC-ee Simulation (Delphes)","C"); // "C" to center the header
  // TLegendEntry *le12 = legend12->AddEntry("","FCC-ee Simulation (Delphes)",""); // "C" to center the header
  // legend12->AddEntry("","e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV",""); //
  // legend12->AddEntry("","\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2",""); //
  // legend12->AddEntry("",luminosity.c_str(),""); //
  // legend12->AddEntry("","|p| > 20 GeV, abs(cos(#theta)) < 0.97",""); //
  // legend12->AddEntry("","s_bc > 0.926",""); //
  // legend12->SetBorderSize(0);
  // legend12->SetTextAlign(12);
  // legend12->SetTextFont(42);
  // legend12->SetTextSize(0.029);
  // le12->SetTextFont(62);
  // legend12->Draw();
  // //
  TLatex* text12 = new TLatex();
  text12->SetNDC();
  text12->SetTextAlign(12);
  text12->SetTextFont(42);
  text12->SetTextSize(0.029);
  text12->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text12->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text12->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text12->DrawLatex(0.19, 0.78, luminosity.c_str());
  text12->DrawLatex(0.19, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text12->DrawLatex(0.19, 0.7, "#bf{WP}: ");
  text12->DrawLatex(0.25, 0.7, "#it{s} vs #it{bc} (1% mistag)");
  //
  auto legend121 = new TLegend(0.72,0.68,0.85,0.89);
  legend121->AddEntry(h_disc_s_ud_S_afterc3_01,"s-jets","f C");
  legend121->AddEntry(h_disc_s_ud_D_afterc3_01,"d-jets","f C");
  legend121->AddEntry(h_disc_s_ud_U_afterc3_01,"u-jets","f C");
  legend121->AddEntry(h_disc_s_ud_C_afterc3_01,"c-jets","f C");
  legend121->AddEntry(h_disc_s_ud_B_afterc3_01,"b-jets","f C");
  //legend121->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legend121->SetBorderSize(0);
  legend121->SetTextAlign(22);
  legend121->SetTextSize(0.029);
  legend121->Draw();


  TCanvas *c13 = new TCanvas("c13","",900,700);
  c13->SetLeftMargin(0.15);
  c13->SetRightMargin(0.05);
  c13->SetTopMargin(0.09);
  c13->SetBottomMargin(0.11);
  THStack *hs13 = new THStack("hs13","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_s_ud_S_afterc3_001->SetFillColor(s_color);
  h_disc_s_ud_B_afterc3_001->SetFillColor(b_color);
  h_disc_s_ud_C_afterc3_001->SetFillColor(c_color);
  h_disc_s_ud_U_afterc3_001->SetFillColor(u_color);
  h_disc_s_ud_D_afterc3_001->SetFillColor(d_color);
  //
  hs13->Add(h_disc_s_ud_B_afterc3_001);
  hs13->Add(h_disc_s_ud_C_afterc3_001);
  hs13->Add(h_disc_s_ud_U_afterc3_001);
  hs13->Add(h_disc_s_ud_D_afterc3_001);
  hs13->Add(h_disc_s_ud_S_afterc3_001);
  hs13->Draw("hist");
  hs13->GetXaxis()->SetTitle("s/(s+b+c)");
  hs13->GetXaxis()->SetTitleSize(0.045);
  hs13->GetYaxis()->SetTitle("jets/0.02");
  hs13->GetYaxis()->SetTitleSize(0.045);
  hs13->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  //hs13->GetYaxis()->SetRangeUser(0., 27000.);   // for regular scale
  hs13->Draw("hist");
  //
  // auto legend13 = new TLegend(0.19,0.62,0.3,0.89);
  // //legend13->SetHeader("FCC-ee Simulation (Delphes)","C"); // "C" to center the header
  // TLegendEntry *le13 = legend13->AddEntry("","FCC-ee Simulation (Delphes)",""); // "C" to center the header
  // legend13->AddEntry("","e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV",""); //
  // legend13->AddEntry("","\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2",""); //
  // legend13->AddEntry("",luminosity.c_str(),""); //
  // legend13->AddEntry("","|p| > 20 GeV, abs(cos(#theta)) < 0.97",""); //
  // legend13->AddEntry("","s_bc > 0.974",""); //
  // legend13->SetBorderSize(0);
  // legend13->SetTextAlign(12);
  // legend13->SetTextFont(42);
  // legend13->SetTextSize(0.029);
  // le13->SetTextFont(62);
  // legend13->Draw();
  // //
  TLatex* text13 = new TLatex();
  text13->SetNDC();
  text13->SetTextAlign(12);
  text13->SetTextFont(42);
  text13->SetTextSize(0.029);
  text13->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text13->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text13->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text13->DrawLatex(0.19, 0.78, luminosity.c_str());
  text13->DrawLatex(0.19, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text13->DrawLatex(0.19, 0.7, "#bf{WP}: ");
  text13->DrawLatex(0.25, 0.7, "#it{s} vs #it{bc} (0.1% mistag)");
  //
  auto legend131 = new TLegend(0.72,0.68,0.85,0.89);
  legend131->AddEntry(h_disc_s_ud_S_afterc3_001,"s-jets","f C");
  legend131->AddEntry(h_disc_s_ud_D_afterc3_001,"d-jets","f C");
  legend131->AddEntry(h_disc_s_ud_U_afterc3_001,"u-jets","f C");
  legend131->AddEntry(h_disc_s_ud_C_afterc3_001,"c-jets","f C");
  legend131->AddEntry(h_disc_s_ud_B_afterc3_001,"b-jets","f C");
  //legend131->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legend131->SetBorderSize(0);
  legend131->SetTextAlign(22);
  legend131->SetTextSize(0.029);
  legend131->Draw();

  // ###########################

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
  
  // ###########################
  gSystem->mkdir("plots_11032025/", true); // create directory if doesn't exist already

  cout<<"Saving Histograms"<<endl;
  c3->Print("plots_11032025/s_ud_disc_trueflav_linear.pdf");
  c3->Print("plots_11032025/s_ud_disc_trueflav_linear.png");
  c3->SetLogy();
  c3->Print("plots_11032025/s_ud_disc_trueflav.pdf");
  c3->Print("plots_11032025/s_ud_disc_trueflav.png");
  //
  c4->Print("plots_11032025/s_bc_disc_trueflav_linear.pdf");
  c4->Print("plots_11032025/s_bc_disc_trueflav_linear.png");
  c4->SetLogy();
  c4->Print("plots_11032025/s_bc_disc_trueflav.pdf");
  c4->Print("plots_11032025/s_bc_disc_trueflav.png");
  //
  c6->Print("plots_11032025/sVud_roc_sbc_001.pdf");
  c6->Print("plots_11032025/sVud_roc_sbc_001.png");
  c6->SetLogy();
  c6->Print("plots_11032025/sVud_roc_sbc_001_log.pdf");
  c6->Print("plots_11032025/sVud_roc_sbc_001_log.png");
  //
  c7->Print("plots_11032025/sVbc_roc.pdf");
  c7->Print("plots_11032025/sVbc_roc.png");
  c7->SetLogy();
  c7->Print("plots_11032025/sVbc_roc_log.pdf");
  c7->Print("plots_11032025/sVbc_roc_log.png");
  //
  c0_d->Print("plots_11032025/d_disc_trueflav_linear.pdf");
  c0_d->Print("plots_11032025/d_disc_trueflav_linear.png");
  c0_d->SetLogy();
  c0_d->Print("plots_11032025/d_disc_trueflav.pdf");
  c0_d->Print("plots_11032025/d_disc_trueflav.png");
  //
  c0_s->Print("plots_11032025/s_disc_trueflav_linear.pdf");
  c0_s->Print("plots_11032025/s_disc_trueflav_linear.png");
  c0_s->SetLogy();
  c0_s->Print("plots_11032025/s_disc_trueflav.pdf");
  c0_s->Print("plots_11032025/s_disc_trueflav.png");
  //
  c0_u->Print("plots_11032025/u_disc_trueflav_linear.pdf");
  c0_u->Print("plots_11032025/u_disc_trueflav_linear.png");
  c0_u->SetLogy();
  c0_u->Print("plots_11032025/u_disc_trueflav.pdf");
  c0_u->Print("plots_11032025/u_disc_trueflav.png");
  //
  c0_b->Print("plots_11032025/b_disc_trueflav_linear.pdf");
  c0_b->Print("plots_11032025/b_disc_trueflav_linear.png");
  c0_b->SetLogy();
  c0_b->Print("plots_11032025/b_disc_trueflav.pdf");
  c0_b->Print("plots_11032025/b_disc_trueflav.png");
  //
  c0_c->Print("plots_11032025/c_disc_trueflav_linear.pdf");
  c0_c->Print("plots_11032025/c_disc_trueflav_linear.png");
  c0_c->SetLogy();
  c0_c->Print("plots_11032025/c_disc_trueflav.pdf");
  c0_c->Print("plots_11032025/c_disc_trueflav.png");
  //
  c1->Print("plots_11032025/s_ud_disc_trueflav_afterc2_linear.pdf");
  c1->Print("plots_11032025/s_ud_disc_trueflav_afterc2_linear.png");
  c1->SetLogy();
  c1->Print("plots_11032025/s_ud_disc_trueflav_afterc2.pdf");
  c1->Print("plots_11032025/s_ud_disc_trueflav_afterc2.png");
  //
  c2->Print("plots_11032025/s_bc_disc_trueflav_afterc2_linear.pdf");
  c2->Print("plots_11032025/s_bc_disc_trueflav_afterc2_linear.png");
  c2->SetLogy();
  c2->Print("plots_11032025/s_bc_disc_trueflav_afterc2.pdf");
  c2->Print("plots_11032025/s_bc_disc_trueflav_afterc2.png");
  //
  c10->Print("plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_10_linear.pdf");
  c10->Print("plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_10_linear.png");
  c10->SetLogy();
  c10->Print("plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_10.pdf");
  c10->Print("plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_10.png");
  //
  c12->Print("plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_01_linear.pdf");
  c12->Print("plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_01_linear.png");
  c12->SetLogy();
  c12->Print("plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_01.pdf");
  c12->Print("plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_01.png");
  //
  c13->Print("plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_001_linear.pdf");
  c13->Print("plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_001_linear.png");
  c13->SetLogy();
  c13->Print("plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_001.pdf");
  c13->Print("plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_001.png");


  TString histfname;
  histfname = "hists_discriminants.root";
  TFile *histFile = new TFile(histfname,"RECREATE");
  //
  h_disc_s_B->Write();
  h_disc_s_C->Write();
  h_disc_s_U->Write();
  h_disc_s_D->Write();
  h_disc_s_S->Write();
  //
  h_disc_b_B->Write();
  h_disc_b_C->Write();
  h_disc_b_U->Write();
  h_disc_b_D->Write();
  h_disc_b_S->Write();
  //
  h_disc_c_B->Write();
  h_disc_c_C->Write();
  h_disc_c_U->Write();
  h_disc_c_D->Write();
  h_disc_c_S->Write();
  //
  h_disc_u_B->Write();
  h_disc_u_C->Write();
  h_disc_u_U->Write();
  h_disc_u_D->Write();
  h_disc_u_S->Write();
  //
  h_disc_d_B->Write();
  h_disc_d_C->Write();
  h_disc_d_U->Write();
  h_disc_d_D->Write();
  h_disc_d_S->Write();
  //
  h_disc_s_bc_B->Write();
  h_disc_s_bc_C->Write();
  h_disc_s_bc_U->Write();
  h_disc_s_bc_D->Write();
  h_disc_s_bc_S->Write();
  //
  h_disc_s_ud_B->Write();
  h_disc_s_ud_C->Write();
  h_disc_s_ud_U->Write();
  h_disc_s_ud_D->Write();
  h_disc_s_ud_S->Write();
  //
  h_disc_s_bc_B_afterc2->Write();
  h_disc_s_bc_C_afterc2->Write();
  h_disc_s_bc_U_afterc2->Write();
  h_disc_s_bc_D_afterc2->Write();
  h_disc_s_bc_S_afterc2->Write();
  //
  h_disc_s_ud_B_afterc2->Write();
  h_disc_s_ud_C_afterc2->Write();
  h_disc_s_ud_U_afterc2->Write();
  h_disc_s_ud_D_afterc2->Write();
  h_disc_s_ud_S_afterc2->Write();
  //
  h_disc_s_ud_B_afterc3_10->Write();
  h_disc_s_ud_C_afterc3_10->Write();
  h_disc_s_ud_U_afterc3_10->Write();
  h_disc_s_ud_D_afterc3_10->Write();
  h_disc_s_ud_S_afterc3_10->Write();
  //
  h_disc_s_ud_B_afterc3_01->Write();
  h_disc_s_ud_C_afterc3_01->Write();
  h_disc_s_ud_U_afterc3_01->Write();
  h_disc_s_ud_D_afterc3_01->Write();
  h_disc_s_ud_S_afterc3_01->Write();
  //
  h_disc_s_ud_B_afterc3_001->Write();
  h_disc_s_ud_C_afterc3_001->Write();
  h_disc_s_ud_U_afterc3_001->Write();
  h_disc_s_ud_D_afterc3_001->Write();
  h_disc_s_ud_S_afterc3_001->Write();
  //
  histFile->Close();
  cout<<"Histograms written to file and file closed"<<endl;
  
  cout<<endl;
  return -1;
}
