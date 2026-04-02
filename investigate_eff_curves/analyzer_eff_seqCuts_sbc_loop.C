// efficiency plots (tagged/after p & theta cut): b vs c, c vs s, s vs ud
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


//#################### b vs c #########################
//##      eff                mistag     discriminant ##
//## 0.965473+-0.000348423  0.10045        0.186     ## 10%

//#################### c vs s #########################
//##      eff                mistag     discriminant ##
//## 0.895369+-0.00035313   0.100901       0.256     ## 10%

//#################### s vs ud ########################
//##      eff                mistag     discriminant ##
//## 0.400518+-0.000437778  0.100639       0.58      ## 10%

//=========================================================

//#################### b vs c #########################
//##      eff                mistag     discriminant ##
//## 0.867817+-0.000358258  0.010051       0.84      ## 1%

//#################### c vs s #########################
//##      eff                mistag     discriminant ##
//## 0.779412+-0.000366728  0.0100396      0.824     ## 1%

//#################### s vs ud ########################
//##      eff                mistag     discriminant ##
//## 0.102939+-0.000766314  0.0101031      0.822     ## 1%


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
#include <TGraphErrors.h>
#include <TLatex.h>
//#include <TBox.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <TStyle.h>
#include <TColor.h>

using namespace std;

float jet_p_cut         = 20;   // |p| > 20 GeV
float jet_cos_theta_cut = 0.97; // |cos(theta)| > 0.97 ## 1.97 FOR TEST
// float jet_cos_theta_cut = 0.5;// 60-120 degrees

float bVc_cut_10  = 0.186; // WP -> 10% mistag
float cVs_cut_10  = 0.256; // WP -> 10% mistag
float sVud_cut_10 = 0.58;  // WP -> 10% mistag

float bVc_cut_01  = 0.84;  // WP -> 1% mistag
float cVs_cut_01  = 0.824; // WP -> 1% mistag
float sVud_cut_01 = 0.822; // WP -> 1% mistag

int total_jets = 0;
int total_b_jets = 0, total_c_jets = 0, total_u_jets = 0, total_d_jets = 0, total_s_jets = 0, total_uds_jets =0;
int b_c1 = 0, c_c1 = 0, s_c1 = 0, u_c1 = 0, d_c1 = 0;
int b_c2 = 0, c_c2 = 0, s_c2 = 0, u_c2 = 0, d_c2 = 0;
int b_c3 = 0, c_c3 = 0, s_c3 = 0, u_c3 = 0, d_c3 = 0; // after s-tagging cut

int s_jets_25=0; // s jets under 25 GeV

int p_bins = 40;
int theta_bins = 50;
//
float p_min=20.;
float p_max=55.;

// store variables

///////////////////////////////
TH1F* h_disc_bVc_B = new TH1F("h_disc_bVc_B","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_bVc_C = new TH1F("h_disc_bVc_C","FCC-ee Delphes Simulation",500,0.,1.);
// TH1F* h_disc_bVc_U = new TH1F("h_disc_bVc_U","FCC-ee Delphes Simulation",500,0.,1.);
// TH1F* h_disc_bVc_D = new TH1F("h_disc_bVc_D","FCC-ee Delphes Simulation",500,0.,1.);
// TH1F* h_disc_bVc_S = new TH1F("h_disc_bVc_S","FCC-ee Delphes Simulation",500,0.,1.);
//
// TH1F* h_disc_cVs_B = new TH1F("h_disc_cVs_B","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_cVs_C = new TH1F("h_disc_cVs_C","FCC-ee Delphes Simulation",500,0.,1.);
// TH1F* h_disc_cVs_U = new TH1F("h_disc_cVs_U","FCC-ee Delphes Simulation",500,0.,1.);
// TH1F* h_disc_cVs_D = new TH1F("h_disc_cVs_D","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_cVs_S = new TH1F("h_disc_cVs_S","FCC-ee Delphes Simulation",500,0.,1.);
//
// TH1F* h_disc_sVud_B = new TH1F("h_disc_sVud_B","FCC-ee Delphes Simulation",500,0.,1.);
// TH1F* h_disc_sVud_C = new TH1F("h_disc_sVud_C","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_sVud_U = new TH1F("h_disc_sVud_U","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_sVud_D = new TH1F("h_disc_sVud_D","FCC-ee Delphes Simulation",500,0.,1.);
TH1F* h_disc_sVud_S = new TH1F("h_disc_sVud_S","FCC-ee Delphes Simulation",500,0.,1.);
//
TH1F* h_pMag_B = new TH1F("h_pMag_B","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
TH1F* h_pMag_C = new TH1F("h_pMag_C","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
TH1F* h_pMag_S = new TH1F("h_pMag_S","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
TH1F* h_pMag_U = new TH1F("h_pMag_U","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
TH1F* h_pMag_D = new TH1F("h_pMag_D","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
//
TH1F* h_theta_B = new TH1F("h_theta_B","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
TH1F* h_theta_C = new TH1F("h_theta_C","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
TH1F* h_theta_S = new TH1F("h_theta_S","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
TH1F* h_theta_U = new TH1F("h_theta_U","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
TH1F* h_theta_D = new TH1F("h_theta_D","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
//
TH1F* h_pMag_B_afterTag = new TH1F("h_pMag_B_afterTag","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
TH1F* h_pMag_C_afterTag = new TH1F("h_pMag_C_afterTag","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
TH1F* h_pMag_S_afterTag = new TH1F("h_pMag_S_afterTag","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
// TH1F* h_pMag_U_afterTag = new TH1F("h_pMag_U_afterTag","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
// TH1F* h_pMag_D_afterTag = new TH1F("h_pMag_D_afterTag","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
//
TH1F* h_theta_B_afterTag = new TH1F("h_theta_B_afterTag","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
TH1F* h_theta_C_afterTag = new TH1F("h_theta_C_afterTag","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
TH1F* h_theta_S_afterTag = new TH1F("h_theta_S_afterTag","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
// TH1F* h_theta_U_afterTag = new TH1F("h_theta_U_afterTag","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
// TH1F* h_theta_D_afterTag = new TH1F("h_theta_D_afterTag","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
//
TH1F* h_pMag_B_afterTag_10 = new TH1F("h_pMag_B_afterTag_10","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
TH1F* h_pMag_C_afterTag_10 = new TH1F("h_pMag_C_afterTag_10","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
TH1F* h_pMag_S_afterTag_10 = new TH1F("h_pMag_S_afterTag_10","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
// TH1F* h_pMag_U_afterTag = new TH1F("h_pMag_U_afterTag","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
// TH1F* h_pMag_D_afterTag = new TH1F("h_pMag_D_afterTag","FCC-ee Delphes Simulation",p_bins,p_min,p_max);
//
TH1F* h_theta_B_afterTag_10 = new TH1F("h_theta_B_afterTag_10","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
TH1F* h_theta_C_afterTag_10 = new TH1F("h_theta_C_afterTag_10","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
TH1F* h_theta_S_afterTag_10 = new TH1F("h_theta_S_afterTag_10","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
// TH1F* h_theta_U_afterTag = new TH1F("h_theta_U_afterTag","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
// TH1F* h_theta_D_afterTag = new TH1F("h_theta_D_afterTag","FCC-ee Delphes Simulation",theta_bins,0.,3.14);
//

void process_eff(string inputfile)
{
  TFile* file = new TFile(inputfile.c_str(),"READ");
  TTree* tree1 = (TTree*) file->Get("tree");
  int nJets = tree1->GetEntries();
  total_jets += nJets;
  // if(f%10 == 0) cout<<"Number of jets in "<<inputfile<<": "<<nJets<<endl;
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
  int cntr = 0; // to count printouts

  // jet loop
  //nJets = 10;
  // while(tree.Next())
  for(unsigned int evt=0; evt<nJets; evt++)
    //for(unsigned int evt=0; evt<5; evt++)
    {
      tree1->GetEntry(evt);
	  
      TLorentzVector p4_Ji(jetPx,jetPy,jetPz,jetE);

      // define disciminants
      float bVc = flav[0]/(flav[0]+flav[1]); // b vs c
      float cVs = flav[1]/(flav[1]+flav[2]); // c vs s
      float sVud = flav[2]/(flav[2]+flav[3]+flav[4]); // s vs ud

      if (true_flav[0] == 1)
	{
	  total_b_jets++;
	  // p cut
	  if(p4_Ji.P() > jet_p_cut)
	    {
	      b_c1++;
	      // theta cut
	      if(abs(TMath::Cos(p4_Ji.Theta())) < jet_cos_theta_cut)
		{
		  b_c2++;
		  //
		  h_disc_bVc_B->Fill(bVc);
		  //
		  h_pMag_B->Fill(p4_Ji.P());
		  h_theta_B->Fill(p4_Ji.Theta());
		  //
		  if(bVc > bVc_cut_01)
		    {
		      h_pMag_B_afterTag->Fill(p4_Ji.P());
		      h_theta_B_afterTag->Fill(p4_Ji.Theta());
		    }
		  if(bVc > bVc_cut_10)
		    {
		      h_pMag_B_afterTag_10->Fill(p4_Ji.P());
		      h_theta_B_afterTag_10->Fill(p4_Ji.Theta());
		    }
		}
	    }
	}
      else if(true_flav[1] == 1)
	{
	  total_c_jets++;
	  // p cut
	  if(p4_Ji.P() > jet_p_cut)
	    {
	      c_c1++;
	      // theta cut
	      if(abs(TMath::Cos(p4_Ji.Theta())) < jet_cos_theta_cut)
		{
		  c_c2++;
		  //
		  h_disc_bVc_C->Fill(bVc);
		  h_disc_cVs_C->Fill(cVs);
		  //
		  h_pMag_C->Fill(p4_Ji.P());
		  h_theta_C->Fill(p4_Ji.Theta());
		  //
		  if(cVs > cVs_cut_01)
		    {
		      h_pMag_C_afterTag->Fill(p4_Ji.P());
		      h_theta_C_afterTag->Fill(p4_Ji.Theta());
		    }
		  if(cVs > cVs_cut_10)
		    {
		      h_pMag_C_afterTag_10->Fill(p4_Ji.P());
		      h_theta_C_afterTag_10->Fill(p4_Ji.Theta());
		    }
		}
	    }
	}
      else if(true_flav[2] == 1)
	{
	  total_s_jets++;
	  if(p4_Ji.P() > jet_p_cut && p4_Ji.P() < 25) s_jets_25++;
	  // p cut
	  if(p4_Ji.P() > jet_p_cut)
	  // if(p4_Ji.P() > jet_p_cut && p4_Ji.P() < 23)
	    {
	      s_c1++;
	      // theta cut
	      if(abs(TMath::Cos(p4_Ji.Theta())) < jet_cos_theta_cut)
		{
		  if(p4_Ji.P() > jet_p_cut && p4_Ji.P() < 23 && cntr<50)
		    {
		      cout<<"cntr:\tb\t\tc\t\ts\t\tu\t\td"<<endl;
		      cout<<cntr<<"\t"<<flav[0]<<"\t"<<flav[1]<<"\t"<<flav[2]<<"\t"<<flav[3]<<"\t"<<flav[4]<<endl;
		      cntr++;
		    }
		  
		  s_c2++;
		  //
		  h_disc_cVs_S->Fill(cVs);
		  h_disc_sVud_S->Fill(sVud);
		  //
		  h_pMag_S->Fill(p4_Ji.P());
		  h_theta_S->Fill(p4_Ji.Theta());
		  //
		  if(sVud > sVud_cut_01)
		    {
		      h_pMag_S_afterTag->Fill(p4_Ji.P());
		      h_theta_S_afterTag->Fill(p4_Ji.Theta());
		    }
		  if(sVud > sVud_cut_10)
		    {
		      s_c3++;
		      h_pMag_S_afterTag_10->Fill(p4_Ji.P());
		      h_theta_S_afterTag_10->Fill(p4_Ji.Theta());
		    }
		}
	    }
	}
      else if(true_flav[3] == 1)
	{
	  total_u_jets++;
	  // p cut
	  if(p4_Ji.P() > jet_p_cut)
	  // if(p4_Ji.P() > jet_p_cut && p4_Ji.P() < 23)
	    {
	      u_c1++;
	      // theta cut
	      if(abs(TMath::Cos(p4_Ji.Theta())) < jet_cos_theta_cut)
		{
		  u_c2++;
		  //
		  h_disc_sVud_U->Fill(sVud);
		  //
		  h_pMag_U->Fill(p4_Ji.P());
		  h_theta_U->Fill(p4_Ji.Theta());
		  //
		  // if(sVud > sVud_cut_01)
		  //   {
		  //     h_pMag_S_afterTag->Fill(p4_Ji.P());
		  //     h_theta_S_afterTag->Fill(p4_Ji.Theta());
		  //   }
		  if(sVud > sVud_cut_10)
		    {
		      u_c3++;
		      // h_pMag_U_afterTag_10->Fill(p4_Ji.P());
		      // h_theta_S_afterTag_10->Fill(p4_Ji.Theta());
		    }
		}
	    }
	}
      else if(true_flav[4] == 1)
	{
	  total_d_jets++;
	  // p cut
	  if(p4_Ji.P() > jet_p_cut)
	  // if(p4_Ji.P() > jet_p_cut && p4_Ji.P() < 23)
	    {
	      d_c1++;
	      // theta cut
	      if(abs(TMath::Cos(p4_Ji.Theta())) < jet_cos_theta_cut)
		{
		  d_c2++;
		  //
		  h_disc_sVud_D->Fill(sVud);
		  //
		  h_pMag_D->Fill(p4_Ji.P());
		  h_theta_D->Fill(p4_Ji.Theta());
		  if(sVud > sVud_cut_10)
		    {
		      d_c3++;
		      // h_pMag_U_afterTag_10->Fill(p4_Ji.P());
		      // h_theta_S_afterTag_10->Fill(p4_Ji.Theta());
		    }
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
  // if(f%10 == 0)
  //   {
  //     cout<<inputfile<<" closed"<<endl;
  //     cout<<"====================="<<endl<<endl;
  //   }
}

int main()
{
  // Read files in loop
  // for(int f = 11; f < 100; f++)
  //   //for(int f = 11; f < 12; f++)
  //   {
  //     //string inputfile = "evaluated_files/raw_predictions_"+to_string(f)+".root";
  //     string inputfile = "/pnfs/iihe/fcc/store/user/eploerer/post_inference/02_06_23/p8_ee_Zbb_ecm91/raw_predictions_p8_ee_Zbb_ecm91_"+to_string(f)+".root";
  //     process_eff(inputfile, f);
  //   }

  string inputfile = "raw_predictions_chunk_10.root";
  process_eff(inputfile);

  cout<<"After running on one file"<<endl;
  cout<<"Total jets (b, c, u, d, s): "<<total_b_jets<<", "<<total_c_jets<<", "<<total_u_jets<<", "<<total_d_jets<<", "<<total_s_jets<<endl;

  // for(int f = 11; f < 100; f++)
  //   //for(int f = 11; f < 12; f++)
  //   {
  //     //string inputfile = "evaluated_files/raw_predictions_"+to_string(f)+".root";
  //     string inputfile = "/pnfs/iihe/fcc/store/user/eploerer/post_inference/02_06_23/p8_ee_Zcc_ecm91/raw_predictions_p8_ee_Zcc_ecm91_"+to_string(f)+".root";
  //     process_eff(inputfile, f);
  //   }

  // cout<<"After running on Zcc files"<<endl;
  // cout<<"Total jets (b, c, u, d, s): "<<total_b_jets<<", "<<total_c_jets<<", "<<total_u_jets<<", "<<total_d_jets<<", "<<total_s_jets<<endl;

  // for(int f = 33; f < 300; f++)
  //   //for(int f = 33; f < 36; f++)
  //   {
  //     //string inputfile = "evaluated_files/raw_predictions_"+to_string(f)+".root";
  //     string inputfile = "/pnfs/iihe/fcc/store/user/eploerer/post_inference/02_06_23/p8_ee_Zuds_ecm91/raw_predictions_p8_ee_Zuds_ecm91_"+to_string(f)+".root";
  //     process_eff(inputfile, f);
  //   }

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

  cout<<"s (after tag): "<<s_c3<<endl;
  cout<<"u (after tag): "<<u_c3<<endl;
  cout<<"d (after tag): "<<d_c3<<endl;
  //
  cout<<"s (after tag): "<<(float)s_c3/(float)s_c2<<endl;
  cout<<"u (after tag): "<<(float)u_c3/(float)u_c2<<endl;
  cout<<"d (after tag): "<<(float)d_c3/(float)d_c2<<endl;

  cout<<endl<<"fraction of jets (20-25 GeV): "<<(float)s_jets_25/(float)s_c1<<endl<<endl;
  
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
  //  cout<<"scaling histograms..."<<endl;

  //
  int nbins = h_disc_bVc_B->GetNbinsX();
  //
  // -------- b vs c -------- //
  //
  double d_total_sig=0; // to store error on signal
  double total_sig=h_disc_bVc_B->IntegralAndError(1,nbins,d_total_sig);   // total b-jet entries and the error
  double total_bkg=h_disc_bVc_C->Integral(1,nbins);   // c bkg-jet entries
  //
  double x_axis[nbins]; // to store discriminant cuts
  double x_roc_bVc[nbins], y_roc_bVc[nbins];
  double x_roc_err[nbins];
  //
  cout<<"#################################################"<<endl;
  cout<<"####################  b V c  ####################"<<endl;
  cout<<"#################################################"<<endl;
  cout<<"##        eff          mistag    disctriminant ##"<<endl;
  //
  for(unsigned int h=1; h<nbins+1; h++)
    {
      double sig=0, bkg=0;
      double d_sig=0;
      sig = h_disc_bVc_B->IntegralAndError(h,nbins,d_sig);
      bkg = h_disc_bVc_C->Integral(h,nbins);
      x_axis[h-1] = h_disc_bVc_B->GetBinLowEdge(h);
      //
      x_roc_bVc[h-1] = sig/total_sig; // eff
      y_roc_bVc[h-1] = bkg/total_bkg; // fake rate
      //
      x_roc_err[h-1] = sqrt((d_sig*d_sig/(sig*sig)) + (d_total_sig*d_total_sig/(total_sig*total_sig))); // d_eff/eff
      //
      // if(y_roc_bVc[h-1]<0.011 && y_roc_bVc[h-1]>0.009) cout<<"## "<<x_roc_bVc[h-1]<<"+-"<<x_roc_err[h-1]<<"     "<<y_roc_bVc[h-1]<<"      "<<x_axis[h-1]<<"  ##"<<endl;
      // if(y_roc_bVc[h-1]<0.105 && y_roc_bVc[h-1]>0.095) cout<<"## "<<x_roc_bVc[h-1]<<"+-"<<x_roc_err[h-1]<<"     "<<y_roc_bVc[h-1]<<"      "<<x_axis[h-1]<<"  ##"<<endl;
    }
  cout<<"#################################################"<<endl;

  //

  nbins = h_disc_cVs_C->GetNbinsX();
  //
  // -------- c vs s -------- //
  //
  d_total_sig=0; // to store error on signal
  total_sig=h_disc_cVs_C->IntegralAndError(1,nbins,d_total_sig);   // total c-jet entries and the error
  total_bkg=h_disc_cVs_S->Integral(1,nbins);   // s bkg-jet entries
  //
  // fill(begin(x_axis), end(x_axis), 0);
  // fill(begin(x_roc_err), end(x_roc_err), 0);
  double x_roc_cVs[nbins], y_roc_cVs[nbins];
  //
  cout<<"#################################################"<<endl;
  cout<<"####################  c V s  ####################"<<endl;
  cout<<"#################################################"<<endl;
  cout<<"##        eff          mistag    disctriminant ##"<<endl;
  //
  for(unsigned int h=1; h<nbins+1; h++)
    {
      double sig=0, bkg=0;
      double d_sig=0;
      sig = h_disc_cVs_C->IntegralAndError(h,nbins,d_sig);
      bkg = h_disc_cVs_S->Integral(h,nbins);
      x_axis[h-1] = h_disc_cVs_C->GetBinLowEdge(h);
      //
      x_roc_cVs[h-1] = sig/total_sig; // eff
      y_roc_cVs[h-1] = bkg/total_bkg; // fake rate
      //
      x_roc_err[h-1] = sqrt((d_sig*d_sig/(sig*sig)) + (d_total_sig*d_total_sig/(total_sig*total_sig))); // d_eff/eff
      //
      // if(y_roc_cVs[h-1]<0.011 && y_roc_cVs[h-1]>0.009) cout<<"## "<<x_roc_cVs[h-1]<<"+-"<<x_roc_err[h-1]<<"     "<<y_roc_cVs[h-1]<<"      "<<x_axis[h-1]<<"  ##"<<endl;
      // if(y_roc_cVs[h-1]<0.105 && y_roc_cVs[h-1]>0.095) cout<<"## "<<x_roc_cVs[h-1]<<"+-"<<x_roc_err[h-1]<<"     "<<y_roc_cVs[h-1]<<"      "<<x_axis[h-1]<<"  ##"<<endl;
    }
  cout<<"#################################################"<<endl;

  //

  nbins = h_disc_sVud_S->GetNbinsX();
  //
  // -------- s vs ud -------- //
  //
  d_total_sig=0; // to store error on signal
  total_sig=h_disc_sVud_S->IntegralAndError(1,nbins,d_total_sig);   // total s-jet entries and the error
  total_bkg=h_disc_sVud_U->Integral(1,nbins) + h_disc_sVud_D->Integral(1,nbins);   // ud bkg-jet entries
  //
  // fill(begin(x_axis), end(x_axis), 0);
  // fill(begin(x_roc_err), end(x_roc_err), 0);
  double x_roc_sVud[nbins], y_roc_sVud[nbins];
  //
  cout<<"#################################################"<<endl;
  cout<<"####################  s V ud  ###################"<<endl;
  cout<<"#################################################"<<endl;
  cout<<"##        eff          mistag    disctriminant ##"<<endl;
  //
  for(unsigned int h=1; h<nbins+1; h++)
    {
      double sig=0, bkg=0;
      double d_sig=0;
      sig = h_disc_sVud_S->IntegralAndError(h,nbins,d_sig);
      bkg = h_disc_sVud_U->Integral(h,nbins) + h_disc_sVud_D->Integral(h,nbins);
      x_axis[h-1] = h_disc_sVud_S->GetBinLowEdge(h);
      //
      x_roc_sVud[h-1] = sig/total_sig; // eff
      y_roc_sVud[h-1] = bkg/total_bkg; // fake rate
      //
      x_roc_err[h-1] = sqrt((d_sig*d_sig/(sig*sig)) + (d_total_sig*d_total_sig/(total_sig*total_sig))); // d_eff/eff
      //
      // if(y_roc_sVud[h-1]<0.011 && y_roc_sVud[h-1]>0.009) cout<<"## "<<x_roc_sVud[h-1]<<"+-"<<x_roc_err[h-1]<<"     "<<y_roc_sVud[h-1]<<"      "<<x_axis[h-1]<<"  ##"<<endl;
      // if(y_roc_sVud[h-1]<0.105 && y_roc_sVud[h-1]>0.095) cout<<"## "<<x_roc_sVud[h-1]<<"+-"<<x_roc_err[h-1]<<"     "<<y_roc_sVud[h-1]<<"      "<<x_axis[h-1]<<"  ##"<<endl;
    }
  cout<<"#################################################"<<endl;

  //

  // Efficiency (momentum)
  nbins = h_pMag_B->GetNbinsX();
  //
  double eff_b_p[nbins], eff_c_p[nbins], eff_s_p[nbins];
  double err_eff_b_p[nbins], err_eff_c_p[nbins], err_eff_s_p[nbins];
  double x_eff_b_p[nbins], x_eff_c_p[nbins], x_eff_s_p[nbins]; // x axis (momentum)
  double err_x_eff_b_p[nbins], err_x_eff_c_p[nbins], err_x_eff_s_p[nbins];
  //
  double eff_b_p_10[nbins], eff_c_p_10[nbins], eff_s_p_10[nbins];
  double err_eff_b_p_10[nbins], err_eff_c_p_10[nbins], err_eff_s_p_10[nbins];
  //
  for(unsigned int h=1; h<nbins+1; h++)
    {
      //
      eff_b_p[h] = 0.0;
      eff_c_p[h] = 0.0;
      eff_s_p[h] = 0.0;
      err_eff_b_p[h] = 0.0;
      err_eff_c_p[h] = 0.0;
      err_eff_s_p[h] = 0.0;
      x_eff_b_p[h] = 0.0;
      x_eff_c_p[h] = 0.0;
      x_eff_s_p[h] = 0.0;
      err_x_eff_b_p[h] = 0.0;
      err_x_eff_c_p[h] = 0.0;
      err_x_eff_s_p[h] = 0.0;
      eff_b_p_10[h] = 0.0;
      eff_c_p_10[h] = 0.0;
      eff_s_p_10[h] = 0.0;
      err_eff_b_p_10[h] = 0.0;
      err_eff_c_p_10[h] = 0.0;
      err_eff_s_p_10[h] = 0.0;

      // b vs c
      double nom   = h_pMag_B_afterTag->GetBinContent(h);
      double nom_10= h_pMag_B_afterTag_10->GetBinContent(h);
      double denom = h_pMag_B->GetBinContent(h);
      double err_nom   = h_pMag_B_afterTag->GetBinError(h);
      double err_nom_10= h_pMag_B_afterTag_10->GetBinError(h);
      double err_denom = h_pMag_B->GetBinError(h);
      if(denom>0)
	{
	  eff_b_p[h-1] = nom/denom;
	  err_eff_b_p[h-1] = (nom/denom)*sqrt((err_nom*err_nom/(nom*nom)) + (err_denom*err_denom/(denom*denom)));
	  x_eff_b_p[h-1] = h_pMag_B->GetBinLowEdge(h);
	  //
	  eff_b_p_10[h-1] = nom_10/denom;
	  err_eff_b_p_10[h-1] = (nom_10/denom)*sqrt((err_nom_10*err_nom_10/(nom_10*nom_10)) + (err_denom*err_denom/(denom*denom)));
	}
      else x_eff_b_p[h-1] = 0.;
      
      // c vs s
      nom   = h_pMag_C_afterTag->GetBinContent(h);
      nom_10= h_pMag_C_afterTag_10->GetBinContent(h);
      denom = h_pMag_C->GetBinContent(h);
      err_nom   = h_pMag_C_afterTag->GetBinError(h);
      err_nom_10= h_pMag_C_afterTag_10->GetBinError(h);
      err_denom = h_pMag_C->GetBinError(h);
      if(denom>0)
	{
	  eff_c_p[h-1] = nom/denom;
	  err_eff_c_p[h-1] = (nom/denom)*sqrt((err_nom*err_nom/(nom*nom)) + (err_denom*err_denom/(denom*denom)));
	  x_eff_c_p[h-1] = h_pMag_C->GetBinLowEdge(h);
	  //
	  eff_c_p_10[h-1] = nom_10/denom;
	  err_eff_c_p_10[h-1] = (nom_10/denom)*sqrt((err_nom_10*err_nom_10/(nom_10*nom_10)) + (err_denom*err_denom/(denom*denom)));
	}
      else x_eff_c_p[h-1] = 0.;
      
      // s vs ud
      nom   = h_pMag_S_afterTag->GetBinContent(h);
      nom_10= h_pMag_S_afterTag_10->GetBinContent(h);
      denom = h_pMag_S->GetBinContent(h);
      err_nom_10= h_pMag_S_afterTag_10->GetBinError(h);
      err_denom = h_pMag_S->GetBinError(h);
      if(denom>0)
	{
	  eff_s_p[h-1] = nom/denom;
	  err_eff_s_p[h-1] = (nom/denom)*sqrt((err_nom*err_nom/(nom*nom)) + (err_denom*err_denom/(denom*denom)));
	  x_eff_s_p[h-1] = h_pMag_S->GetBinLowEdge(h);
	  //
	  eff_s_p_10[h-1] = nom_10/denom;
	  err_eff_s_p_10[h-1] = (nom_10/denom)*sqrt((err_nom_10*err_nom_10/(nom_10*nom_10)) + (err_denom*err_denom/(denom*denom)));
	}
      else x_eff_s_p[h-1] = 0.;
    }

  // Efficiency (theta)
  nbins = h_theta_B->GetNbinsX();
  //
  double eff_b_theta[nbins], eff_c_theta[nbins], eff_s_theta[nbins];
  double err_eff_b_theta[nbins], err_eff_c_theta[nbins], err_eff_s_theta[nbins];
  double x_eff_b_theta[nbins], x_eff_c_theta[nbins], x_eff_s_theta[nbins]; // x axis (momentum)
  double err_x_eff_b_theta[nbins], err_x_eff_c_theta[nbins], err_x_eff_s_theta[nbins];
  //
  double eff_b_theta_10[nbins], eff_c_theta_10[nbins], eff_s_theta_10[nbins];
  double err_eff_b_theta_10[nbins], err_eff_c_theta_10[nbins], err_eff_s_theta_10[nbins];

  //
  for(unsigned int h=1; h<nbins+1; h++)
    {
      //
      eff_b_theta[h-1] = 0.0;
      eff_c_theta[h-1] = 0.0;
      eff_s_theta[h-1] = 0.0;
      err_eff_b_theta[h-1] = 0.0;
      err_eff_c_theta[h-1] = 0.0;
      err_eff_s_theta[h-1] = 0.0;
      x_eff_b_theta[h-1] = 0.0;
      x_eff_c_theta[h-1] = 0.0;
      x_eff_s_theta[h-1] = 0.0;
      err_x_eff_b_theta[h-1] = 0.0;
      err_x_eff_c_theta[h-1] = 0.0;
      err_x_eff_s_theta[h-1] = 0.0;
      eff_b_theta_10[h-1] = 0.0;
      eff_c_theta_10[h-1] = 0.0;
      eff_s_theta_10[h-1] = 0.0;
      err_eff_b_theta_10[h-1] = 0.0;
      err_eff_c_theta_10[h-1] = 0.0;
      err_eff_s_theta_10[h-1] = 0.0;
      // // error check
      // if(err_x_eff_b_theta[h]!=0) err_x_eff_b_theta[h]=0;
      // b vs c
      double nom   = h_theta_B_afterTag->GetBinContent(h);
      double nom_10= h_theta_B_afterTag_10->GetBinContent(h);
      double denom = h_theta_B->GetBinContent(h);
      double err_nom   = h_theta_B_afterTag->GetBinError(h);
      double err_nom_10= h_theta_B_afterTag_10->GetBinError(h);
      double err_denom = h_theta_B->GetBinError(h);
      if(denom>0)
	{
	  eff_b_theta[h-1] = nom/denom;
	  err_eff_b_theta[h-1] = (nom/denom)*sqrt((err_nom*err_nom/(nom*nom)) + (err_denom*err_denom/(denom*denom)));
	  x_eff_b_theta[h-1] = h_theta_B->GetBinLowEdge(h);
	  //
	  eff_b_theta_10[h-1] = nom_10/denom;
	  err_eff_b_theta_10[h-1] = (nom_10/denom)*sqrt((err_nom_10*err_nom_10/(nom_10*nom_10)) + (err_denom*err_denom/(denom*denom)));
	}
      else x_eff_b_theta[h-1] = 14.;
      // if(x_eff_b_theta[h-1] == 0.) x_eff_b_theta[h-1] = 14.;
      // if(eff_b_theta[h-1] == 0. && h==1) x_eff_b_theta[h-1] = 14.;
      // x_eff_b_theta[0] = 14.;


      // else cout<<"Something NOT right. x-error = "<<err_x_eff_b_theta[h]<<" for h="<<h<<endl;
      
      // c vs s
      nom   = h_theta_C_afterTag->GetBinContent(h);
      nom_10= h_theta_C_afterTag_10->GetBinContent(h);
      denom = h_theta_C->GetBinContent(h);
      err_nom   = h_theta_C_afterTag->GetBinError(h);
      err_nom_10= h_theta_C_afterTag_10->GetBinError(h);
      err_denom = h_theta_C->GetBinError(h);
      if(denom>0)
	{
	  eff_c_theta[h-1] = nom/denom;
	  err_eff_c_theta[h-1] = (nom/denom)*sqrt((err_nom*err_nom/(nom*nom)) + (err_denom*err_denom/(denom*denom)));
	  x_eff_c_theta[h-1] = h_theta_C->GetBinLowEdge(h);
	  //
	  eff_c_theta_10[h-1] = nom_10/denom;
	  err_eff_c_theta_10[h-1] = (nom_10/denom)*sqrt((err_nom_10*err_nom_10/(nom_10*nom_10)) + (err_denom*err_denom/(denom*denom)));
	}
      
      // s vs ud
      nom   = h_theta_S_afterTag->GetBinContent(h);
      nom_10= h_theta_S_afterTag_10->GetBinContent(h);
      denom = h_theta_S->GetBinContent(h);
      err_nom   = h_theta_S_afterTag->GetBinError(h);
      err_nom_10= h_theta_S_afterTag_10->GetBinError(h);
      err_denom = h_theta_S->GetBinError(h);
      if(denom>0)
	{
	  eff_s_theta[h-1] = nom/denom;
	  err_eff_s_theta[h-1] = (nom/denom)*sqrt((err_nom*err_nom/(nom*nom)) + (err_denom*err_denom/(denom*denom)));
	  x_eff_s_theta[h-1] = h_theta_S->GetBinLowEdge(h);
	  //
	  eff_s_theta_10[h-1] = nom_10/denom;
	  err_eff_s_theta_10[h-1] = (nom_10/denom)*sqrt((err_nom_10*err_nom_10/(nom_10*nom_10)) + (err_denom*err_denom/(denom*denom)));
	}
    }

  cout<<"x_eff_b_theta: ";
  for(double x : x_eff_b_theta) cout<<x<<", ";
  cout<<endl;
  cout<<"eff_b_theta: ";
  for(double x : eff_b_theta) cout<<x<<", ";
  cout<<endl;
  //
  
  //
  int b_color = TColor::GetColor("#332288");
  int c_color = TColor::GetColor("#44AA99");
  int s_color = TColor::GetColor("#117733");
  int u_color = TColor::GetColor("#AA4499");
  int d_color = TColor::GetColor("#882255");
  //
  
  // plot
  cout<<"plotting histograms now ..."<<endl;
  
  //
  TCanvas *c1 = new TCanvas("c1","",700,700);
  c1->SetLeftMargin(0.15);
  c1->SetRightMargin(0.05);
  c1->SetTopMargin(0.09);
  c1->SetBottomMargin(0.11);
  THStack *hs1 = new THStack("hs1","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_bVc_B->SetFillColor(b_color);
  h_disc_bVc_C->SetFillColor(c_color);
  //
  hs1->Add(h_disc_bVc_C);
  hs1->Add(h_disc_bVc_B);
  hs1->Draw("hist");
  //hs1->GetXaxis()->SetTitle("s/(s+u+d) after 1^{st} cut");
  hs1->GetXaxis()->SetTitle("b/(b+c)");
  hs1->GetXaxis()->SetTitleSize(0.045);
  hs1->GetYaxis()->SetTitle("jets/0.02");
  hs1->GetYaxis()->SetTitleSize(0.045);
  // hs1->SetMinimum(1e3);
  // hs1->SetMaximum(4e7);
  hs1->Draw("hist");
  //
  TLatex* text1 = new TLatex();
  text1->SetNDC();
  text1->SetTextAlign(12);
  text1->SetTextFont(42);
  text1->SetTextSize(0.029);
  text1->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text1->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text1->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text1->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  //
  auto legend1 = new TLegend(0.8,0.68,0.93,0.89);
  legend1->AddEntry(h_disc_bVc_B,"b-jets","f C");
  legend1->AddEntry(h_disc_bVc_C,"c-jets","f C");
  //legend1->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legend1->SetBorderSize(0);
  legend1->SetTextAlign(22);
  legend1->SetTextSize(0.029);
  legend1->Draw();
  //

  TCanvas *c2 = new TCanvas("c2","",700,700);
  c2->SetLeftMargin(0.15);
  c2->SetRightMargin(0.05);
  c2->SetTopMargin(0.09);
  c2->SetBottomMargin(0.11);
  THStack *hs2 = new THStack("hs2","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_cVs_S->SetFillColor(s_color);
  h_disc_cVs_C->SetFillColor(c_color);
  //
  hs2->Add(h_disc_cVs_S);
  hs2->Add(h_disc_cVs_C);
  hs2->Draw("hist");
  //hs2->GetXaxis()->SetTitle("s/(s+u+d) after 1^{st} cut");
  hs2->GetXaxis()->SetTitle("b/(b+c)");
  hs2->GetXaxis()->SetTitleSize(0.045);
  hs2->GetYaxis()->SetTitle("jets/0.02");
  hs2->GetYaxis()->SetTitleSize(0.045);
  // hs2->SetMinimum(1e3);
  // hs2->SetMaximum(4e7);
  hs2->Draw("hist");
  //
  TLatex* text2 = new TLatex();
  text2->SetNDC();
  text2->SetTextAlign(12);
  text2->SetTextFont(42);
  text2->SetTextSize(0.029);
  text2->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text2->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text2->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text2->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  //
  auto legend2 = new TLegend(0.8,0.68,0.93,0.89);
  legend2->AddEntry(h_disc_cVs_C,"c-jets","f C");
  legend2->AddEntry(h_disc_cVs_S,"s-jets","f C");
  //legend2->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legend2->SetBorderSize(0);
  legend2->SetTextAlign(22);
  legend2->SetTextSize(0.029);
  legend2->Draw();
  //

  TCanvas *c3 = new TCanvas("c3","",700,700);
  c3->SetLeftMargin(0.15);
  c3->SetRightMargin(0.05);
  c3->SetTopMargin(0.09);
  c3->SetBottomMargin(0.11);
  THStack *hs3 = new THStack("hs3","");
  //gStyle->SetPalette(kOcean);
  //
  h_disc_sVud_S->SetFillColor(s_color);
  h_disc_sVud_U->SetFillColor(u_color);
  h_disc_sVud_D->SetFillColor(d_color);
  //
  // h_disc_sVud_S->SetLineColor(s_color);
  // h_disc_sVud_U->SetLineColor(u_color);
  // h_disc_sVud_D->SetLineColor(d_color);
  // //
  // h_disc_sVud_S->SetLineWidth(3);
  // h_disc_sVud_U->SetLineWidth(3);
  // h_disc_sVud_D->SetLineWidth(3);
  //
  hs3->Add(h_disc_sVud_U);
  hs3->Add(h_disc_sVud_D);
  hs3->Add(h_disc_sVud_S);
  hs3->Draw("hist");
  //hs3->GetXaxis()->SetTitle("s/(s+u+d) after 1^{st} cut");
  hs3->GetXaxis()->SetTitle("s/(s+u+d)");
  hs3->GetXaxis()->SetTitleSize(0.045);
  hs3->GetYaxis()->SetTitle("jets/0.02");
  hs3->GetYaxis()->SetTitleSize(0.045);
  // hs3->SetMinimum(1e3);
  // hs3->SetMaximum(4e7);
  hs3->Draw("hist");
  //
  TLatex* text3 = new TLatex();
  text3->SetNDC();
  text3->SetTextAlign(12);
  text3->SetTextFont(42);
  text3->SetTextSize(0.029);
  text3->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text3->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text3->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text3->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  //
  auto legend3 = new TLegend(0.8,0.68,0.93,0.89);
  legend3->AddEntry(h_disc_sVud_S,"s-jets","f C");
  legend3->AddEntry(h_disc_sVud_D,"d-jets","f C");
  legend3->AddEntry(h_disc_sVud_U,"u-jets","f C");
  //legend3->AddEntry(h_zmass_0,"Z #rightarrow Undefined","f C");
  legend3->SetBorderSize(0);
  legend3->SetTextAlign(22);
  legend3->SetTextSize(0.029);
  legend3->Draw();
  //

  TCanvas *c4 = new TCanvas("c4","FCC-ee Delphes Simulation",700,700);
  c4->SetLeftMargin(0.15);
  c4->SetRightMargin(0.05);
  c4->SetTopMargin(0.09);
  c4->SetBottomMargin(0.11);
  //
  h_pMag_S->GetXaxis()->SetTitle("|p| [GeV]");
  h_pMag_S->GetXaxis()->SetTitleSize(0.045);
  h_pMag_S->GetYaxis()->SetTitle("Yield (Jets)");
  h_pMag_S->GetYaxis()->SetTitleSize(0.045);
  h_pMag_S->SetTitle("");
  h_pMag_S->Draw("hist");
  h_pMag_C->Draw("hist SAME");
  h_pMag_B->Draw("hist SAME");
  h_pMag_U->Draw("hist SAME");
  h_pMag_D->Draw("hist SAME");
  h_pMag_S->SetStats(0);
  //
  h_pMag_B->SetLineColor(b_color);
  h_pMag_C->SetLineColor(c_color);
  h_pMag_S->SetLineColor(s_color);
  h_pMag_U->SetLineColor(u_color);
  h_pMag_D->SetLineColor(d_color);
  //
  h_pMag_B->SetLineWidth(2);
  h_pMag_C->SetLineWidth(2);
  h_pMag_S->SetLineWidth(2);
  h_pMag_U->SetLineWidth(2);
  h_pMag_D->SetLineWidth(2);
  //
  TLatex* text4 = new TLatex();
  text4->SetNDC();
  text4->SetTextAlign(12);
  text4->SetTextFont(42);
  text4->SetTextSize(0.029);
  text4->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text4->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text4->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text4->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  //
  auto legend4 = new TLegend(0.8,0.68,0.93,0.89);
  legend4->AddEntry(h_pMag_B,"Z #rightarrow b#bar{b}","l C");
  legend4->AddEntry(h_pMag_C,"Z #rightarrow c#bar{c}","l C");
  legend4->AddEntry(h_pMag_S,"Z #rightarrow s#bar{s}","l C");
  legend4->AddEntry(h_pMag_U,"Z #rightarrow u#bar{u}","l C");
  legend4->AddEntry(h_pMag_D,"Z #rightarrow d#bar{d}","l C");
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
  h_theta_S->GetXaxis()->SetTitle("#theta");
  h_theta_S->GetXaxis()->SetTitleSize(0.045);
  h_theta_S->GetYaxis()->SetTitle("Yield (Jets)");
  h_theta_S->GetYaxis()->SetTitleSize(0.045);
  h_theta_S->SetTitle("");
  h_theta_S->Draw("hist");
  h_theta_C->Draw("hist SAME");
  h_theta_B->Draw("hist SAME");
  h_theta_U->Draw("hist SAME");
  h_theta_D->Draw("hist SAME");
  h_theta_S->SetStats(0);
  //
  h_theta_B->SetLineColor(b_color);
  h_theta_C->SetLineColor(c_color);
  h_theta_S->SetLineColor(s_color);
  h_theta_U->SetLineColor(u_color);
  h_theta_D->SetLineColor(d_color);
  //
  h_theta_B->SetLineWidth(2);
  h_theta_C->SetLineWidth(2);
  h_theta_S->SetLineWidth(2);
  h_theta_U->SetLineWidth(2);
  h_theta_D->SetLineWidth(2);
  //
  TLatex* text5 = new TLatex();
  text5->SetNDC();
  text5->SetTextAlign(12);
  text5->SetTextFont(42);
  text5->SetTextSize(0.029);
  text5->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text5->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text5->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text5->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  //
  auto legend5 = new TLegend(0.8,0.68,0.93,0.89);
  legend5->AddEntry(h_theta_B,"Z #rightarrow b#bar{b}","l C");
  legend5->AddEntry(h_theta_C,"Z #rightarrow c#bar{c}","l C");
  legend5->AddEntry(h_theta_S,"Z #rightarrow s#bar{s}","l C");
  legend5->AddEntry(h_theta_U,"Z #rightarrow u#bar{u}","l C");
  legend5->AddEntry(h_theta_D,"Z #rightarrow d#bar{d}","l C");
  legend5->SetBorderSize(0);
  legend5->SetTextAlign(22);
  legend5->SetTextSize(0.029);
  legend5->Draw();
  //

  //
  nbins = h_disc_bVc_B->GetNbinsX();
  //
  TCanvas *c_bVc = new TCanvas("c_bVc","",700,700);
  gPad->SetGrid();
  TGraph* g_bVc = new TGraph(nbins,x_roc_bVc,y_roc_bVc);
  g_bVc->SetName("g_bVc");
  g_bVc->SetTitle("b V c (b/(b+c));Signal Efficiency (#epsilon_{b});Background Efficiency (#epsilon_{c})");
  g_bVc->Draw("AC");
  //

  TCanvas *c_cVs = new TCanvas("c_cVs","",700,700);
  gPad->SetGrid();
  TGraph* g_cVs = new TGraph(nbins,x_roc_cVs,y_roc_cVs);
  g_cVs->SetName("g_cVs");
  g_cVs->SetTitle("c V s (c/(c+s));Signal Efficiency (#epsilon_{c});Background Efficiency (#epsilon_{s})");
  g_cVs->Draw("AC");
  //

  TCanvas *c_sVud = new TCanvas("c_sVud","",700,700);
  gPad->SetGrid();
  TGraph* g_sVud = new TGraph(nbins,x_roc_sVud,y_roc_sVud);
  g_sVud->SetName("g_sVud");
  g_sVud->SetTitle("s V ud (s/(s+u+d));Signal Efficiency (#epsilon_{s});Background Efficiency (#epsilon_{ud})");
  g_sVud->Draw("AC");
  //

  //
  nbins = h_pMag_B->GetNbinsX();
  //
  TCanvas *c_bVc_eff_p = new TCanvas("c_bVc_eff_p","",700,700);
  gPad->SetGrid();
  TGraphErrors* g_bVc_eff_p = new TGraphErrors(nbins,x_eff_b_p,eff_b_p,err_x_eff_b_p,err_eff_b_p);
  g_bVc_eff_p->SetName("g_bVc_eff_p");
  g_bVc_eff_p->SetMarkerStyle(8);
  g_bVc_eff_p->SetMarkerSize(0.5);
  g_bVc_eff_p->SetMinimum(0.);
  g_bVc_eff_p->SetMaximum(1.4);
  g_bVc_eff_p->GetXaxis()->SetRangeUser(18.,55.);
  g_bVc_eff_p->SetTitle("FCC-ee Delphes Simulation;jet |p| [GeV];Signal Efficiency (#epsilon_{b});");
  g_bVc_eff_p->Draw("AP");
  //
  TLatex* text_bVc_eff_p = new TLatex();
  text_bVc_eff_p->SetNDC();
  text_bVc_eff_p->SetTextAlign(12);
  text_bVc_eff_p->SetTextFont(42);
  text_bVc_eff_p->SetTextSize(0.029);
  text_bVc_eff_p->DrawLatex(0.16, 0.87, "#bf{FCC-ee Simulation (Delphes)}");
  text_bVc_eff_p->DrawLatex(0.16, 0.83, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text_bVc_eff_p->DrawLatex(0.16, 0.79, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text_bVc_eff_p->DrawLatex(0.16, 0.76, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text_bVc_eff_p->DrawLatex(0.16, 0.72, "#bf{WP:} b vs c (1% mistag)");
  //
  // TBox* box_bVc_eff_p = new TBox(0.14,0.7,0.65,0.89);
  // box_bVc_eff_p->SetFillColor(kWhite);
  // box_bVc_eff_p->SetFillStyle(1001);
  // box_bVc_eff_p->Draw("l");
  //
  
  //
  TCanvas *c_bVc_eff_p_10 = new TCanvas("c_bVc_eff_p_10","",700,700);
  gPad->SetGrid();
  TGraphErrors* g_bVc_eff_p_10 = new TGraphErrors(nbins,x_eff_b_p,eff_b_p_10,err_x_eff_b_p,err_eff_b_p_10);
  g_bVc_eff_p_10->SetName("g_bVc_eff_p_10");
  g_bVc_eff_p_10->SetMarkerStyle(8);
  g_bVc_eff_p_10->SetMarkerSize(0.5);
  g_bVc_eff_p_10->SetMinimum(0.);
  g_bVc_eff_p_10->SetMaximum(1.4);
  g_bVc_eff_p_10->GetXaxis()->SetRangeUser(18.,55.);
  g_bVc_eff_p_10->SetTitle("FCC-ee Delphes Simulation;jet |p| [GeV];Signal Efficiency (#epsilon_{b});");
  g_bVc_eff_p_10->Draw("AP");
  //
  TLatex* text_bVc_eff_p_10 = new TLatex();
  text_bVc_eff_p_10->SetNDC();
  text_bVc_eff_p_10->SetTextAlign(12);
  text_bVc_eff_p_10->SetTextFont(42);
  text_bVc_eff_p_10->SetTextSize(0.029);
  text_bVc_eff_p_10->DrawLatex(0.16, 0.87, "#bf{FCC-ee Simulation (Delphes)}");
  text_bVc_eff_p_10->DrawLatex(0.16, 0.83, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text_bVc_eff_p_10->DrawLatex(0.16, 0.79, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text_bVc_eff_p_10->DrawLatex(0.16, 0.76, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text_bVc_eff_p_10->DrawLatex(0.16, 0.72, "#bf{WP:} b vs c (10% mistag)");
  //
  
  TCanvas *c_cVs_eff_p = new TCanvas("c_cVs_eff_p","",700,700);
  gPad->SetGrid();
  TGraphErrors* g_cVs_eff_p = new TGraphErrors(nbins,x_eff_c_p,eff_c_p,err_x_eff_c_p,err_eff_c_p);
  g_cVs_eff_p->SetName("g_cVs_eff_p");
  g_cVs_eff_p->SetMarkerStyle(8);
  g_cVs_eff_p->SetMarkerSize(0.5);
  g_cVs_eff_p->SetMinimum(0.);
  g_cVs_eff_p->SetMaximum(1.4);
  g_cVs_eff_p->GetXaxis()->SetRangeUser(18.,55.);
  g_cVs_eff_p->SetTitle("FCC-ee Delphes Simulation;jet |p| [GeV];Signal Efficiency (#epsilon_{c});");
  g_cVs_eff_p->Draw("AP");
  //
  TLatex* text_cVs_eff_p = new TLatex();
  text_cVs_eff_p->SetNDC();
  text_cVs_eff_p->SetTextAlign(12);
  text_cVs_eff_p->SetTextFont(42);
  text_cVs_eff_p->SetTextSize(0.029);
  text_cVs_eff_p->DrawLatex(0.16, 0.87, "#bf{FCC-ee Simulation (Delphes)}");
  text_cVs_eff_p->DrawLatex(0.16, 0.83, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text_cVs_eff_p->DrawLatex(0.16, 0.79, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text_cVs_eff_p->DrawLatex(0.16, 0.76, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text_cVs_eff_p->DrawLatex(0.16, 0.72, "#bf{WP:} c vs s (1% mistag)");
  //

  TCanvas *c_cVs_eff_p_10 = new TCanvas("c_cVs_eff_p_10","",700,700);
  gPad->SetGrid();
  TGraphErrors* g_cVs_eff_p_10 = new TGraphErrors(nbins,x_eff_c_p,eff_c_p_10,err_x_eff_c_p,err_eff_c_p_10);
  g_cVs_eff_p_10->SetName("g_cVs_eff_p_10");
  g_cVs_eff_p_10->SetMarkerStyle(8);
  g_cVs_eff_p_10->SetMarkerSize(0.5);
  g_cVs_eff_p_10->SetMinimum(0.);
  g_cVs_eff_p_10->SetMaximum(1.4);
  g_cVs_eff_p_10->GetXaxis()->SetRangeUser(18.,55.);
  g_cVs_eff_p_10->SetTitle("FCC-ee Delphes Simulation;jet |p| [GeV];Signal Efficiency (#epsilon_{c});");
  g_cVs_eff_p_10->Draw("AP");
  //
  TLatex* text_cVs_eff_p_10 = new TLatex();
  text_cVs_eff_p_10->SetNDC();
  text_cVs_eff_p_10->SetTextAlign(12);
  text_cVs_eff_p_10->SetTextFont(42);
  text_cVs_eff_p_10->SetTextSize(0.029);
  text_cVs_eff_p_10->DrawLatex(0.16, 0.87, "#bf{FCC-ee Simulation (Delphes)}");
  text_cVs_eff_p_10->DrawLatex(0.16, 0.83, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text_cVs_eff_p_10->DrawLatex(0.16, 0.79, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text_cVs_eff_p_10->DrawLatex(0.16, 0.76, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text_cVs_eff_p_10->DrawLatex(0.16, 0.72, "#bf{WP:} c vs s (10% mistag)");
  //

  TCanvas *c_sVud_eff_p = new TCanvas("c_sVud_eff_p","",700,700);
  gPad->SetGrid();
  TGraphErrors* g_sVud_eff_p = new TGraphErrors(nbins,x_eff_s_p,eff_s_p,err_x_eff_s_p,err_eff_s_p);
  g_sVud_eff_p->SetName("g_sVud_eff_p");
  g_sVud_eff_p->SetMarkerStyle(8);
  g_sVud_eff_p->SetMarkerSize(0.5);
  g_sVud_eff_p->SetMinimum(0.);
  g_sVud_eff_p->SetMaximum(0.35);
  g_sVud_eff_p->SetTitle("FCC-ee Delphes Simulation;jet |p| [GeV];Signal Efficiency (#epsilon_{s});");
  g_sVud_eff_p->Draw("AP");
  //
  TLatex* text_sVud_eff_p = new TLatex();
  text_sVud_eff_p->SetNDC();
  text_sVud_eff_p->SetTextAlign(12);
  text_sVud_eff_p->SetTextFont(42);
  text_sVud_eff_p->SetTextSize(0.029);
  text_sVud_eff_p->DrawLatex(0.16, 0.87, "#bf{FCC-ee Simulation (Delphes)}");
  text_sVud_eff_p->DrawLatex(0.16, 0.83, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text_sVud_eff_p->DrawLatex(0.16, 0.79, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text_sVud_eff_p->DrawLatex(0.16, 0.76, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text_sVud_eff_p->DrawLatex(0.16, 0.72, "#bf{WP:} s vs ud (1% mistag)");
  //

  TCanvas *c_sVud_eff_p_10 = new TCanvas("c_sVud_eff_p_10","",700,700);
  gPad->SetGrid();
  TGraphErrors* g_sVud_eff_p_10 = new TGraphErrors(nbins,x_eff_s_p,eff_s_p_10,err_x_eff_s_p,err_eff_s_p_10);
  g_sVud_eff_p_10->SetName("g_sVud_eff_p_10");
  g_sVud_eff_p_10->SetMarkerStyle(8);
  g_sVud_eff_p_10->SetMarkerSize(0.5);
  g_sVud_eff_p_10->SetMinimum(0.2);
  g_sVud_eff_p_10->SetMaximum(0.9);
  g_sVud_eff_p_10->GetXaxis()->SetRangeUser(18.,55.);
  g_sVud_eff_p_10->SetTitle("FCC-ee Delphes Simulation;jet |p| [GeV];Signal Efficiency (#epsilon_{s});");
  g_sVud_eff_p_10->Draw("AP");
  //
  TLatex* text_sVud_eff_p_10 = new TLatex();
  text_sVud_eff_p_10->SetNDC();
  text_sVud_eff_p_10->SetTextAlign(12);
  text_sVud_eff_p_10->SetTextFont(42);
  text_sVud_eff_p_10->SetTextSize(0.029);
  text_sVud_eff_p_10->DrawLatex(0.16, 0.87, "#bf{FCC-ee Simulation (Delphes)}");
  text_sVud_eff_p_10->DrawLatex(0.16, 0.83, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text_sVud_eff_p_10->DrawLatex(0.16, 0.79, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text_sVud_eff_p_10->DrawLatex(0.16, 0.76, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text_sVud_eff_p_10->DrawLatex(0.16, 0.72, "#bf{WP:} s vs ud (10% mistag)");
  //

  //
  nbins = h_theta_B->GetNbinsX();
  //
  TCanvas *c_bVc_eff_theta = new TCanvas("c_bVc_eff_theta","",700,700);
  gPad->SetGrid();
  TGraphErrors* g_bVc_eff_theta = new TGraphErrors(nbins,x_eff_b_theta,eff_b_theta,err_x_eff_b_theta,err_eff_b_theta);
  g_bVc_eff_theta->SetName("g_bVc_eff_theta");
  g_bVc_eff_theta->SetMarkerStyle(8);
  g_bVc_eff_theta->SetMarkerSize(0.5);
  g_bVc_eff_theta->SetMinimum(0.);
  g_bVc_eff_theta->SetMaximum(1.2);
  g_bVc_eff_theta->GetXaxis()->SetRangeUser(0.,3.14);
  // g_bVc_eff_theta->SetTitle("FCC-ee Delphes Simulation;#theta;Signal Efficiency (#epsilon_{b});");
  g_bVc_eff_theta->Draw("AP");
  //
  TLatex* text_bVc_eff_theta = new TLatex();
  text_bVc_eff_theta->SetNDC();
  text_bVc_eff_theta->SetTextAlign(12);
  text_bVc_eff_theta->SetTextFont(42);
  text_bVc_eff_theta->SetTextSize(0.029);
  text_bVc_eff_theta->DrawLatex(0.16, 0.87, "#bf{FCC-ee Simulation (Delphes)}");
  text_bVc_eff_theta->DrawLatex(0.16, 0.83, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text_bVc_eff_theta->DrawLatex(0.16, 0.79, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text_bVc_eff_theta->DrawLatex(0.16, 0.76, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text_bVc_eff_theta->DrawLatex(0.16, 0.72, "#bf{WP:} b vs c (1% mistag)");
  //

  TCanvas *c_bVc_eff_theta_10 = new TCanvas("c_bVc_eff_theta_10","",700,700);
  gPad->SetGrid();
  TGraphErrors* g_bVc_eff_theta_10 = new TGraphErrors(nbins,x_eff_b_theta,eff_b_theta_10,err_x_eff_b_theta,err_eff_b_theta_10);
  g_bVc_eff_theta_10->SetName("g_bVc_eff_theta_10");
  g_bVc_eff_theta_10->SetMarkerStyle(8);
  g_bVc_eff_theta_10->SetMarkerSize(0.5);
  g_bVc_eff_theta_10->SetMinimum(0.);
  g_bVc_eff_theta_10->SetMaximum(1.2);
  g_bVc_eff_theta_10->SetTitle("FCC-ee Delphes Simulation;#theta;Signal Efficiency (#epsilon_{b});");
  g_bVc_eff_theta_10->Draw("AP");
  //
  TLatex* text_bVc_eff_theta_10 = new TLatex();
  text_bVc_eff_theta_10->SetNDC();
  text_bVc_eff_theta_10->SetTextAlign(12);
  text_bVc_eff_theta_10->SetTextFont(42);
  text_bVc_eff_theta_10->SetTextSize(0.029);
  text_bVc_eff_theta_10->DrawLatex(0.16, 0.87, "#bf{FCC-ee Simulation (Delphes)}");
  text_bVc_eff_theta_10->DrawLatex(0.16, 0.83, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text_bVc_eff_theta_10->DrawLatex(0.16, 0.79, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text_bVc_eff_theta_10->DrawLatex(0.16, 0.76, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text_bVc_eff_theta_10->DrawLatex(0.16, 0.72, "#bf{WP:} b vs c (10% mistag)");
  //

  TCanvas *c_cVs_eff_theta = new TCanvas("c_cVs_eff_theta","",700,700);
  gPad->SetGrid();
  TGraphErrors* g_cVs_eff_theta = new TGraphErrors(nbins,x_eff_c_theta,eff_c_theta,err_x_eff_c_theta,err_eff_c_theta);
  g_cVs_eff_theta->SetName("g_cVs_eff_theta");
  g_cVs_eff_theta->SetMarkerStyle(8);
  g_cVs_eff_theta->SetMarkerSize(0.5);
  g_cVs_eff_theta->SetMinimum(0.);
  g_cVs_eff_theta->SetMaximum(1.);
  g_cVs_eff_theta->SetTitle("FCC-ee Delphes Simulation;#theta;Signal Efficiency (#epsilon_{c});");
  g_cVs_eff_theta->Draw("AP");
  //
  TLatex* text_cVs_eff_theta = new TLatex();
  text_cVs_eff_theta->SetNDC();
  text_cVs_eff_theta->SetTextAlign(12);
  text_cVs_eff_theta->SetTextFont(42);
  text_cVs_eff_theta->SetTextSize(0.029);
  text_cVs_eff_theta->DrawLatex(0.16, 0.87, "#bf{FCC-ee Simulation (Delphes)}");
  text_cVs_eff_theta->DrawLatex(0.16, 0.83, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text_cVs_eff_theta->DrawLatex(0.16, 0.79, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text_cVs_eff_theta->DrawLatex(0.16, 0.76, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text_cVs_eff_theta->DrawLatex(0.16, 0.72, "#bf{WP:} c vs s (1% mistag)");
  //

  TCanvas *c_cVs_eff_theta_10 = new TCanvas("c_cVs_eff_theta_10","",700,700);
  gPad->SetGrid();
  TGraphErrors* g_cVs_eff_theta_10 = new TGraphErrors(nbins,x_eff_c_theta,eff_c_theta_10,err_x_eff_c_theta,err_eff_c_theta_10);
  g_cVs_eff_theta_10->SetName("g_cVs_eff_theta_10");
  g_cVs_eff_theta_10->SetMarkerStyle(8);
  g_cVs_eff_theta_10->SetMarkerSize(0.5);
  g_cVs_eff_theta_10->SetMinimum(0.);
  g_cVs_eff_theta_10->SetMaximum(1.);
  g_cVs_eff_theta_10->SetTitle("FCC-ee Delphes Simulation;#theta;Signal Efficiency (#epsilon_{c});");
  g_cVs_eff_theta_10->Draw("AP");
  //
  TLatex* text_cVs_eff_theta_10 = new TLatex();
  text_cVs_eff_theta_10->SetNDC();
  text_cVs_eff_theta_10->SetTextAlign(12);
  text_cVs_eff_theta_10->SetTextFont(42);
  text_cVs_eff_theta_10->SetTextSize(0.029);
  text_cVs_eff_theta_10->DrawLatex(0.16, 0.87, "#bf{FCC-ee Simulation (Delphes)}");
  text_cVs_eff_theta_10->DrawLatex(0.16, 0.83, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text_cVs_eff_theta_10->DrawLatex(0.16, 0.79, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text_cVs_eff_theta_10->DrawLatex(0.16, 0.76, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text_cVs_eff_theta_10->DrawLatex(0.16, 0.72, "#bf{WP:} c vs s (10% mistag)");
  //

  TCanvas *c_sVud_eff_theta = new TCanvas("c_sVud_eff_theta","",700,700);
  gPad->SetGrid();
  TGraphErrors* g_sVud_eff_theta = new TGraphErrors(nbins,x_eff_s_theta,eff_s_theta,err_x_eff_s_theta,err_eff_s_theta);
  g_sVud_eff_theta->SetName("g_sVud_eff_theta");
  g_sVud_eff_theta->SetMarkerStyle(8);
  g_sVud_eff_theta->SetMarkerSize(0.5);
  g_sVud_eff_theta->SetMinimum(0.);
  g_sVud_eff_theta->SetMaximum(0.16);
  g_sVud_eff_theta->SetTitle("FCC-ee Delphes Simulation;#theta;Signal Efficiency (#epsilon_{s});");
  g_sVud_eff_theta->Draw("AP");
  //
  TLatex* text_sVud_eff_theta = new TLatex();
  text_sVud_eff_theta->SetNDC();
  text_sVud_eff_theta->SetTextAlign(12);
  text_sVud_eff_theta->SetTextFont(42);
  text_sVud_eff_theta->SetTextSize(0.029);
  text_sVud_eff_theta->DrawLatex(0.16, 0.87, "#bf{FCC-ee Simulation (Delphes)}");
  text_sVud_eff_theta->DrawLatex(0.16, 0.83, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text_sVud_eff_theta->DrawLatex(0.16, 0.79, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text_sVud_eff_theta->DrawLatex(0.16, 0.76, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text_sVud_eff_theta->DrawLatex(0.16, 0.72, "#bf{WP:} s vs ud (1% mistag)");
  //

  TCanvas *c_sVud_eff_theta_10 = new TCanvas("c_sVud_eff_theta_10","",700,700);
  gPad->SetGrid();
  TGraphErrors* g_sVud_eff_theta_10 = new TGraphErrors(nbins,x_eff_s_theta,eff_s_theta_10,err_x_eff_s_theta,err_eff_s_theta_10);
  g_sVud_eff_theta_10->SetName("g_sVud_eff_theta_10");
  g_sVud_eff_theta_10->SetMarkerStyle(8);
  g_sVud_eff_theta_10->SetMarkerSize(0.5);
  g_sVud_eff_theta_10->SetMinimum(0.);
  g_sVud_eff_theta_10->SetMaximum(0.16);
  g_sVud_eff_theta_10->SetTitle("FCC-ee Delphes Simulation;#theta;Signal Efficiency (#epsilon_{s});");
  g_sVud_eff_theta_10->Draw("AP");
  //
  TLatex* text_sVud_eff_theta_10 = new TLatex();
  text_sVud_eff_theta_10->SetNDC();
  text_sVud_eff_theta_10->SetTextAlign(12);
  text_sVud_eff_theta_10->SetTextFont(42);
  text_sVud_eff_theta_10->SetTextSize(0.029);
  text_sVud_eff_theta_10->DrawLatex(0.16, 0.87, "#bf{FCC-ee Simulation (Delphes)}");
  text_sVud_eff_theta_10->DrawLatex(0.16, 0.83, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text_sVud_eff_theta_10->DrawLatex(0.16, 0.79, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text_sVud_eff_theta_10->DrawLatex(0.16, 0.76, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text_sVud_eff_theta_10->DrawLatex(0.16, 0.72, "#bf{WP:} s vs ud (10% mistag)");
  //

  // ###########################
  // gSystem->mkdir("plots_eff_260624/", true); // create directory if doesn't exist already
  // //
  // cout<<"Saving Histograms"<<endl;
  // c1->Print("plots_eff_260624/bVc_disc_trueflav_linear.pdf");
  // c1->Print("plots_eff_260624/bVc_disc_trueflav_linear.png");
  // c1->SetLogy();
  // c1->Print("plots_eff_260624/bVc_disc_trueflav.pdf");
  // c1->Print("plots_eff_260624/bVc_disc_trueflav.png");
  // //
  // c2->Print("plots_eff_260624/cVs_disc_trueflav_linear.pdf");
  // c2->Print("plots_eff_260624/cVs_disc_trueflav_linear.png");
  // c2->SetLogy();
  // c2->Print("plots_eff_260624/cVs_disc_trueflav.pdf");
  // c2->Print("plots_eff_260624/cVs_disc_trueflav.png");
  // //
  // c3->Print("plots_eff_260624/sVud_disc_trueflav_linear.pdf");
  // c3->Print("plots_eff_260624/sVud_disc_trueflav_linear.png");
  // c3->SetLogy();
  // c3->Print("plots_eff_260624/sVud_disc_trueflav.pdf");
  // c3->Print("plots_eff_260624/sVud_disc_trueflav.png");
  // //
  // c4->Print("plots_eff_260624/pMag_trueflav.pdf");
  // c4->Print("plots_eff_260624/pMag_trueflav.png");
  // c4->SetLogy();
  // c4->Print("plots_eff_260624/pMag_trueflav_log.pdf");
  // c4->Print("plots_eff_260624/pMag_trueflav_log.png");
  // //
  // c5->Print("plots_eff_260624/theta_trueflav.pdf");
  // c5->Print("plots_eff_260624/theta_trueflav.png");
  // c5->SetLogy();
  // c5->Print("plots_eff_260624/theta_trueflav_log.pdf");
  // c5->Print("plots_eff_260624/theta_trueflav_log.png");
  // //
  // c_bVc->Print("plots_eff_260624/bVc_roc.pdf");
  // c_bVc->Print("plots_eff_260624/bVc_roc.png");
  // c_bVc->SetLogy();
  // c_bVc->Print("plots_eff_260624/bVc_roc_log.pdf");
  // c_bVc->Print("plots_eff_260624/bVc_roc_log.png");
  // //
  // c_cVs->Print("plots_eff_260624/cVs_roc.pdf");
  // c_cVs->Print("plots_eff_260624/cVs_roc.png");
  // c_cVs->SetLogy();
  // c_cVs->Print("plots_eff_260624/cVs_roc_log.pdf");
  // c_cVs->Print("plots_eff_260624/cVs_roc_log.png");
  // //
  // c_sVud->Print("plots_eff_260624/sVud_roc.pdf");
  // c_sVud->Print("plots_eff_260624/sVud_roc.png");
  // c_sVud->SetLogy();
  // c_sVud->Print("plots_eff_260624/sVud_roc_log.pdf");
  // c_sVud->Print("plots_eff_260624/sVud_roc_log.png");
  // //
  // c_bVc_eff_p->Print("plots_eff_260624/bVc_eff_p.pdf");
  // c_bVc_eff_p->Print("plots_eff_260624/bVc_eff_p.png");
  // c_bVc_eff_p->SetLogy();
  // c_bVc_eff_p->Print("plots_eff_260624/bVc_eff_p_log.pdf");
  // c_bVc_eff_p->Print("plots_eff_260624/bVc_eff_p_log.png");
  // //
  // c_cVs_eff_p->Print("plots_eff_260624/cVs_eff_p.pdf");
  // c_cVs_eff_p->Print("plots_eff_260624/cVs_eff_p.png");
  // c_cVs_eff_p->SetLogy();
  // c_cVs_eff_p->Print("plots_eff_260624/cVs_eff_p_log.pdf");
  // c_cVs_eff_p->Print("plots_eff_260624/cVs_eff_p_log.png");
  // //
  // c_sVud_eff_p->Print("plots_eff_260624/sVud_eff_p.pdf");
  // c_sVud_eff_p->Print("plots_eff_260624/sVud_eff_p.png");
  // c_sVud_eff_p->SetLogy();
  // c_sVud_eff_p->Print("plots_eff_260624/sVud_eff_p_log.pdf");
  // c_sVud_eff_p->Print("plots_eff_260624/sVud_eff_p_log.png");
  // //
  // c_bVc_eff_theta->Print("plots_eff_260624/bVc_eff_theta.pdf");
  // c_bVc_eff_theta->Print("plots_eff_260624/bVc_eff_theta.png");
  // c_bVc_eff_theta->SetLogy();
  // c_bVc_eff_theta->Print("plots_eff_260624/bVc_eff_theta_log.pdf");
  // c_bVc_eff_theta->Print("plots_eff_260624/bVc_eff_theta_log.png");
  // //
  // c_cVs_eff_theta->Print("plots_eff_260624/cVs_eff_theta.pdf");
  // c_cVs_eff_theta->Print("plots_eff_260624/cVs_eff_theta.png");
  // c_cVs_eff_theta->SetLogy();
  // c_cVs_eff_theta->Print("plots_eff_260624/cVs_eff_theta_log.pdf");
  // c_cVs_eff_theta->Print("plots_eff_260624/cVs_eff_theta_log.png");
  // //
  // c_sVud_eff_theta->Print("plots_eff_260624/sVud_eff_theta.pdf");
  // c_sVud_eff_theta->Print("plots_eff_260624/sVud_eff_theta.png");
  // c_sVud_eff_theta->SetLogy();
  // c_sVud_eff_theta->Print("plots_eff_260624/sVud_eff_theta_log.pdf");
  // c_sVud_eff_theta->Print("plots_eff_260624/sVud_eff_theta_log.png");
  // //
  // c_bVc_eff_p_10->Print("plots_eff_260624/bVc_eff_p_10.pdf");
  // c_bVc_eff_p_10->Print("plots_eff_260624/bVc_eff_p_10.png");
  // c_bVc_eff_p_10->SetLogy();
  // c_bVc_eff_p_10->Print("plots_eff_260624/bVc_eff_p_10_log.pdf");
  // c_bVc_eff_p_10->Print("plots_eff_260624/bVc_eff_p_10_log.png");
  // //
  // c_cVs_eff_p_10->Print("plots_eff_260624/cVs_eff_p_10.pdf");
  // c_cVs_eff_p_10->Print("plots_eff_260624/cVs_eff_p_10.png");
  // c_cVs_eff_p_10->SetLogy();
  // c_cVs_eff_p_10->Print("plots_eff_260624/cVs_eff_p_10_log.pdf");
  // c_cVs_eff_p_10->Print("plots_eff_260624/cVs_eff_p_10_log.png");
  // //
  // c_sVud_eff_p_10->Print("plots_eff_260624/sVud_eff_p_10.pdf");
  // c_sVud_eff_p_10->Print("plots_eff_260624/sVud_eff_p_10.png");
  // c_sVud_eff_p_10->SetLogy();
  // c_sVud_eff_p_10->Print("plots_eff_260624/sVud_eff_p_10_log.pdf");
  // c_sVud_eff_p_10->Print("plots_eff_260624/sVud_eff_p_10_log.png");
  // //
  // c_bVc_eff_theta_10->Print("plots_eff_260624/bVc_eff_theta_10.pdf");
  // c_bVc_eff_theta_10->Print("plots_eff_260624/bVc_eff_theta_10.png");
  // c_bVc_eff_theta_10->SetLogy();
  // c_bVc_eff_theta_10->Print("plots_eff_260624/bVc_eff_theta_10_log.pdf");
  // c_bVc_eff_theta_10->Print("plots_eff_260624/bVc_eff_theta_10_log.png");
  // //
  // c_cVs_eff_theta_10->Print("plots_eff_260624/cVs_eff_theta_10.pdf");
  // c_cVs_eff_theta_10->Print("plots_eff_260624/cVs_eff_theta_10.png");
  // c_cVs_eff_theta_10->SetLogy();
  // c_cVs_eff_theta_10->Print("plots_eff_260624/cVs_eff_theta_10_log.pdf");
  // c_cVs_eff_theta_10->Print("plots_eff_260624/cVs_eff_theta_10_log.png");
  // //
  // c_sVud_eff_theta_10->Print("plots_eff_260624/sVud_eff_theta_10.pdf");
  // c_sVud_eff_theta_10->Print("plots_eff_260624/sVud_eff_theta_10.png");
  // c_sVud_eff_theta_10->SetLogy();
  // c_sVud_eff_theta_10->Print("plots_eff_260624/sVud_eff_theta_10_log.pdf");
  // c_sVud_eff_theta_10->Print("plots_eff_260624/sVud_eff_theta_10_log.png");
  //
  
  TString histfname;
  histfname = "hists_eff.root";
  TFile *histFile = new TFile(histfname,"RECREATE");
  //
  h_disc_bVc_B->Write();
  h_disc_bVc_C->Write();
  //
  h_disc_cVs_C->Write();
  h_disc_cVs_S->Write();
  //
  h_disc_sVud_U->Write();
  h_disc_sVud_D->Write();
  h_disc_sVud_S->Write();
  //
  h_pMag_B->Write();
  h_pMag_C->Write();
  h_pMag_S->Write();
  h_pMag_U->Write();
  h_pMag_D->Write();
  //
  h_theta_B->Write();
  h_theta_C->Write();
  h_theta_S->Write();
  h_theta_U->Write();
  h_theta_D->Write();
  //
  h_pMag_B_afterTag->Write();
  h_pMag_C_afterTag->Write();
  h_pMag_S_afterTag->Write();
  //
  h_theta_B_afterTag->Write();
  h_theta_C_afterTag->Write();
  h_theta_S_afterTag->Write();
  //
  h_pMag_B_afterTag_10->Write();
  h_pMag_C_afterTag_10->Write();
  h_pMag_S_afterTag_10->Write();
  //
  h_theta_B_afterTag_10->Write();
  h_theta_C_afterTag_10->Write();
  h_theta_S_afterTag_10->Write();
  //
  g_bVc->Write();
  g_cVs->Write();
  g_sVud->Write();
  //
  g_bVc_eff_p->Write();
  g_cVs_eff_p->Write();
  g_sVud_eff_p->Write();
  //
  g_bVc_eff_theta->Write();
  g_cVs_eff_theta->Write();
  g_sVud_eff_theta->Write();
  //
  g_bVc_eff_p_10->Write();
  g_cVs_eff_p_10->Write();
  g_sVud_eff_p_10->Write();
  //
  g_bVc_eff_theta_10->Write();
  g_cVs_eff_theta_10->Write();
  g_sVud_eff_theta_10->Write();
  //
  histFile->Close();
  cout<<"Histograms written to file and file closed"<<endl;
  
  cout<<endl;
  return -1;
}
