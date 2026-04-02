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
#include <TMultiGraph.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <TStyle.h>
#include <TColor.h>

using namespace std;

int main()
{
  TFile* h_cuts = new TFile("hists_discriminants.root", "READ");

  TH1F* plt_disc_s_bc_B_afterc2 = (TH1F*)h_cuts->Get("h_disc_s_bc_B_afterc2");
  TH1F* plt_disc_s_bc_C_afterc2 = (TH1F*)h_cuts->Get("h_disc_s_bc_C_afterc2");
  TH1F* plt_disc_s_bc_S_afterc2 = (TH1F*)h_cuts->Get("h_disc_s_bc_S_afterc2");
  TH1F* plt_disc_s_bc_U_afterc2 = (TH1F*)h_cuts->Get("h_disc_s_bc_U_afterc2");
  TH1F* plt_disc_s_bc_D_afterc2 = (TH1F*)h_cuts->Get("h_disc_s_bc_D_afterc2");
  //
  TH1F* plt_disc_s_ud_B_afterc3_10 = (TH1F*)h_cuts->Get("h_disc_s_ud_B_afterc3_10");
  TH1F* plt_disc_s_ud_C_afterc3_10 = (TH1F*)h_cuts->Get("h_disc_s_ud_C_afterc3_10");
  TH1F* plt_disc_s_ud_S_afterc3_10 = (TH1F*)h_cuts->Get("h_disc_s_ud_S_afterc3_10");
  TH1F* plt_disc_s_ud_U_afterc3_10 = (TH1F*)h_cuts->Get("h_disc_s_ud_U_afterc3_10");
  TH1F* plt_disc_s_ud_D_afterc3_10 = (TH1F*)h_cuts->Get("h_disc_s_ud_D_afterc3_10");
  //
  TH1F* plt_disc_s_ud_B_afterc3_01 = (TH1F*)h_cuts->Get("h_disc_s_ud_B_afterc3_01");
  TH1F* plt_disc_s_ud_C_afterc3_01 = (TH1F*)h_cuts->Get("h_disc_s_ud_C_afterc3_01");
  TH1F* plt_disc_s_ud_S_afterc3_01 = (TH1F*)h_cuts->Get("h_disc_s_ud_S_afterc3_01");
  TH1F* plt_disc_s_ud_U_afterc3_01 = (TH1F*)h_cuts->Get("h_disc_s_ud_U_afterc3_01");
  TH1F* plt_disc_s_ud_D_afterc3_01 = (TH1F*)h_cuts->Get("h_disc_s_ud_D_afterc3_01");
  //
  TH1F* plt_disc_s_ud_B_afterc3_001 = (TH1F*)h_cuts->Get("h_disc_s_ud_B_afterc3_001");
  TH1F* plt_disc_s_ud_C_afterc3_001 = (TH1F*)h_cuts->Get("h_disc_s_ud_C_afterc3_001");
  TH1F* plt_disc_s_ud_S_afterc3_001 = (TH1F*)h_cuts->Get("h_disc_s_ud_S_afterc3_001");
  TH1F* plt_disc_s_ud_U_afterc3_001 = (TH1F*)h_cuts->Get("h_disc_s_ud_U_afterc3_001");
  TH1F* plt_disc_s_ud_D_afterc3_001 = (TH1F*)h_cuts->Get("h_disc_s_ud_D_afterc3_001");
  
  //
  int nbins = plt_disc_s_bc_S_afterc2->GetNbinsX();
  //
  // -------- s vs bc -------- //
  //
  double d_total_sig=0;
  double total_sig=plt_disc_s_bc_S_afterc2->IntegralAndError(1,nbins,d_total_sig);   // total s-jet entries and the error
  double total_bkg=plt_disc_s_bc_B_afterc2->Integral(1,nbins) + plt_disc_s_bc_C_afterc2->Integral(1,nbins);   // bc bkg-jet entries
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
      sig = plt_disc_s_bc_S_afterc2->IntegralAndError(h,nbins,d_sig);
      bkg = plt_disc_s_bc_B_afterc2->Integral(h,nbins) + plt_disc_s_bc_C_afterc2->Integral(h,nbins);
      x_axis[h-1] = plt_disc_s_bc_S_afterc2->GetBinLowEdge(h);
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

  nbins = plt_disc_s_ud_S_afterc3_10->GetNbinsX();
  //
  // -------- s vs ud -------- //
  //
  double d_total_sig2_10=0;
  double total_sig2_10=plt_disc_s_ud_S_afterc3_10->IntegralAndError(1,nbins,d_total_sig2_10);   // total s-jet entries
  double total_bkg2_10=plt_disc_s_ud_U_afterc3_10->Integral(1,nbins) + plt_disc_s_ud_D_afterc3_10->Integral(1,nbins);   // ud bkg-jet entries
  //
  double x_axis2_10[nbins];
  double x_roc2_10[nbins], y_roc2_10[nbins];
  double x_roc2_10_err[nbins];
  //
  // double y_sigbkg_10[nbins];      // sig/bkg
  // double y_sigbkg_sqrt_10[nbins]; // sig/sqrt(bkg)
  //
  cout<<"########################################"<<endl;
  cout<<"#############  s V ud (10% bc)##############"<<endl;
  cout<<"########################################"<<endl;
  cout<<"##   eff      mistag    disctriminant ##"<<endl;
  //
  for(unsigned int h=1; h<nbins+1; h++)
    {
      double sig=0, bkg=0;
      double d_sig=0;
      sig = plt_disc_s_ud_S_afterc3_10->IntegralAndError(h,nbins,d_sig);
      bkg = plt_disc_s_ud_U_afterc3_10->Integral(h,nbins) + plt_disc_s_ud_D_afterc3_10->Integral(h,nbins);
      x_axis2_10[h-1] = plt_disc_s_ud_S_afterc3_10->GetBinLowEdge(h);
      //
      // if(bkg>0)
      // 	{
      // 	  y_sigbkg_10[h-1]      = sig/bkg;
      // 	  y_sigbkg_sqrt_10[h-1] = sig/sqrt(bkg);
      // 	}
      //
      x_roc2_10[h-1] = sig/total_sig2_10;
      y_roc2_10[h-1] = bkg/total_bkg2_10;
      //
      x_roc2_10_err[h-1] = sqrt((d_sig*d_sig/(sig*sig)) + (d_total_sig2_10*d_total_sig2_10/(total_sig2_10*total_sig2_10))); // d_eff/eff
    }
  cout<<"########################################"<<endl;

  //
  double d_total_sig2_01=0;
  double total_sig2_01=plt_disc_s_ud_S_afterc3_01->IntegralAndError(1,nbins,d_total_sig2_01);   // total s-jet entries
  double total_bkg2_01=plt_disc_s_ud_U_afterc3_01->Integral(1,nbins) + plt_disc_s_ud_D_afterc3_01->Integral(1,nbins);   // ud bkg-jet entries
  //
  double x_axis2_01[nbins];
  double x_roc2_01[nbins], y_roc2_01[nbins];
  double x_roc2_01_err[nbins];
  //
  // double y_sigbkg[nbins];      // sig/bkg
  // double y_sigbkg_sqrt[nbins]; // sig/sqrt(bkg)
  //
  cout<<"########################################"<<endl;
  cout<<"#############  s V ud (1% bc)##############"<<endl;
  cout<<"########################################"<<endl;
  cout<<"##   eff      mistag    disctriminant ##"<<endl;
  //
  for(unsigned int h=1; h<nbins+1; h++)
    {
      double sig=0, bkg=0;
      double d_sig=0;
      sig = plt_disc_s_ud_S_afterc3_01->IntegralAndError(h,nbins,d_sig);
      bkg = plt_disc_s_ud_U_afterc3_01->Integral(h,nbins) + plt_disc_s_ud_D_afterc3_01->Integral(h,nbins);
      x_axis2_01[h-1] = plt_disc_s_ud_S_afterc3_01->GetBinLowEdge(h);
      //
      // if(bkg>0)
      // 	{
      // 	  y_sigbkg[h-1]      = sig/bkg;
      // 	  y_sigbkg_sqrt[h-1] = sig/sqrt(bkg);
      // 	}
      //
      x_roc2_01[h-1] = sig/total_sig2_01;
      y_roc2_01[h-1] = bkg/total_bkg2_01;
      //
      x_roc2_01_err[h-1] = sqrt((d_sig*d_sig/(sig*sig)) + (d_total_sig2_01*d_total_sig2_01/(total_sig2_01*total_sig2_01))); // d_eff/eff
    }
  cout<<"########################################"<<endl;

  //
  double d_total_sig2=0;
  double total_sig2=plt_disc_s_ud_S_afterc3_001->IntegralAndError(1,nbins,d_total_sig2);   // total s-jet entries
  double total_bkg2=plt_disc_s_ud_U_afterc3_001->Integral(1,nbins) + plt_disc_s_ud_D_afterc3_001->Integral(1,nbins);   // ud bkg-jet entries
  //
  double x_axis2[nbins];
  double x_roc2[nbins], y_roc2[nbins];
  double x_roc2_err[nbins];
  //
  // double y_sigbkg[nbins];      // sig/bkg
  // double y_sigbkg_sqrt[nbins]; // sig/sqrt(bkg)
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
      sig = plt_disc_s_ud_S_afterc3_001->IntegralAndError(h,nbins,d_sig);
      bkg = plt_disc_s_ud_U_afterc3_001->Integral(h,nbins) + plt_disc_s_ud_D_afterc3_001->Integral(h,nbins);
      x_axis2[h-1] = plt_disc_s_ud_S_afterc3_001->GetBinLowEdge(h);
      //
      // if(bkg>0)
      // 	{
      // 	  y_sigbkg[h-1]      = sig/bkg;
      // 	  y_sigbkg_sqrt[h-1] = sig/sqrt(bkg);
      // 	}
      //
      x_roc2[h-1] = sig/total_sig2;
      y_roc2[h-1] = bkg/total_bkg2;
      //
      x_roc2_err[h-1] = sqrt((d_sig*d_sig/(sig*sig)) + (d_total_sig2*d_total_sig2/(total_sig2*total_sig2))); // d_eff/eff
    }
  cout<<"########################################"<<endl;

  //
  string luminosity = "L = 125 ab^{-1}";
  //
  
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

  TCanvas *c6 = new TCanvas("c6","",700,700);
  c6->SetLeftMargin(0.15);
  c6->SetRightMargin(0.05);
  c6->SetTopMargin(0.09);
  c6->SetBottomMargin(0.11);
  gPad->SetGrid();
  //
  TMultiGraph *mg = new TMultiGraph();
  //
  auto g6 = new TGraph(nbins,x_roc2_10,y_roc2_10);
  auto g5 = new TGraph(nbins,x_roc2_01,y_roc2_01);
  auto g4 = new TGraph(nbins,x_roc2,y_roc2);
  //g6->SetTitle("s V ud (s/(s+u+d)) after 1^{st} cut;Signal Efficiency (#epsilon_{s});Background Efficiency (#epsilon_{ud})");
  mg->SetTitle(";Signal Efficiency (#epsilon_{sig});Background Efficiency (#epsilon_{bkg})");
  //
  g6->SetLineColor(c_color);
  g5->SetLineColor(s_color);
  g4->SetLineColor(u_color);
  //
  g6->SetLineWidth(3);
  g5->SetLineWidth(3);
  g4->SetLineWidth(3);
  //
  g5->SetLineStyle(2);
  g4->SetLineStyle(3);
  //
  mg->Add(g6);
  mg->Add(g5);
  mg->Add(g4);
  //
  mg->SetMinimum(0.0006);
  mg->SetMaximum(1.);
  //
  mg->Draw("AC");
  //
  TLatex* text6 = new TLatex();
  text6->SetNDC();
  text6->SetTextAlign(12);
  text6->SetTextFont(42);
  text6->SetTextSize(0.029);
  text6->DrawLatex(0.17, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text6->DrawLatex(0.17, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text6->DrawLatex(0.17, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text6->DrawLatex(0.17, 0.78, luminosity.c_str());
  text6->DrawLatex(0.17, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  //
  auto legend6 = new TLegend(0.65,0.28,0.93,0.43);
  legend6->SetHeader("#bf{anti-#it{b/c} tagging}","C");
  legend6->AddEntry(g6,"10% mistag","l");
  legend6->AddEntry(g5,"1% mistag","l");
  legend6->AddEntry(g4,"0.1% mistag","l");
  legend6->Draw();
  //

  TCanvas *c7 = new TCanvas("c7","",700,700);
  c7->SetLeftMargin(0.15);
  c7->SetRightMargin(0.05);
  c7->SetTopMargin(0.09);
  c7->SetBottomMargin(0.11);
  gPad->SetGrid();
  auto g7 = new TGraph(nbins,x_roc,y_roc);
  g7->SetTitle(";Signal Efficiency (#epsilon_{sig});Background Efficiency (#epsilon_{bkg})");
  //
  g7->SetLineColor(b_color);
  //
  g7->SetLineWidth(3);
  //
  g7->SetMinimum(0.0006);
  g7->SetMaximum(1.);
  //
  g7->Draw("AC");
  //
  TLatex* text7 = new TLatex();
  text7->SetNDC();
  text7->SetTextAlign(12);
  text7->SetTextFont(42);
  text7->SetTextSize(0.029);
  text7->DrawLatex(0.17, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text7->DrawLatex(0.17, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text7->DrawLatex(0.17, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text7->DrawLatex(0.17, 0.78, luminosity.c_str());
  text7->DrawLatex(0.17, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  //

  // AFTER MOMENTUM AND THETA CUTS
  TCanvas *c2 = new TCanvas("c2","",900,700);
  c2->SetLeftMargin(0.15);
  c2->SetRightMargin(0.05);
  c2->SetTopMargin(0.09);
  c2->SetBottomMargin(0.11);
  THStack *hs2 = new THStack("hs2","");
  //gStyle->SetPalette(kOcean);
  //
  plt_disc_s_bc_S_afterc2->SetFillColor(s_color);
  plt_disc_s_bc_B_afterc2->SetFillColor(b_color);
  plt_disc_s_bc_C_afterc2->SetFillColor(c_color);
  plt_disc_s_bc_U_afterc2->SetFillColor(u_color);
  plt_disc_s_bc_D_afterc2->SetFillColor(d_color);
  //
  hs2->Add(plt_disc_s_bc_B_afterc2);
  hs2->Add(plt_disc_s_bc_C_afterc2);
  hs2->Add(plt_disc_s_bc_U_afterc2);
  hs2->Add(plt_disc_s_bc_D_afterc2);
  hs2->Add(plt_disc_s_bc_S_afterc2);
  hs2->Draw("hist");
  hs2->GetXaxis()->SetTitle("s/(s+b+c)");
  hs2->GetXaxis()->SetTitleSize(0.045);
  hs2->GetYaxis()->SetTitle("jets/0.02");
  hs2->GetYaxis()->SetTitleSize(0.045);
  // hs2->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  //hs2->GetYaxis()->SetRangeUser(0., 27000.);   // for regular scale
  hs2->SetMinimum(1e7);
  hs2->SetMaximum(1e12);
  hs2->Draw("hist");
  //
  TLatex* text2 = new TLatex();
  text2->SetNDC();
  text2->SetTextAlign(12);
  text2->SetTextFont(42);
  text2->SetTextSize(0.029);
  text2->DrawLatex(0.18, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text2->DrawLatex(0.18, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text2->DrawLatex(0.18, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text2->DrawLatex(0.18, 0.78, luminosity.c_str());
  text2->DrawLatex(0.18, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  //text2->DrawLatex(0.18, 0.7, s_bc_legend.c_str());
  //
  auto legend21 = new TLegend(0.72,0.68,0.85,0.89);
  legend21->AddEntry(plt_disc_s_bc_S_afterc2,"s-jets","f C");
  legend21->AddEntry(plt_disc_s_bc_D_afterc2,"d-jets","f C");
  legend21->AddEntry(plt_disc_s_bc_U_afterc2,"u-jets","f C");
  legend21->AddEntry(plt_disc_s_bc_C_afterc2,"c-jets","f C");
  legend21->AddEntry(plt_disc_s_bc_B_afterc2,"b-jets","f C");
  //legend21->AddEntry(plt_zmass_0,"Z #rightarrow Undefined","f C");
  legend21->SetBorderSize(0);
  legend21->SetTextAlign(22);
  legend21->SetTextSize(0.029);
  legend21->Draw();
  //

  TCanvas *c10 = new TCanvas("c10","",900,700);
  c10->SetLeftMargin(0.15);
  c10->SetRightMargin(0.05);
  c10->SetTopMargin(0.09);
  c10->SetBottomMargin(0.11);
  THStack *hs10 = new THStack("hs10","");
  //gStyle->SetPalette(kOcean);
  //
  plt_disc_s_ud_S_afterc3_10->SetFillColor(s_color);
  plt_disc_s_ud_B_afterc3_10->SetFillColor(b_color);
  plt_disc_s_ud_C_afterc3_10->SetFillColor(c_color);
  plt_disc_s_ud_U_afterc3_10->SetFillColor(u_color);
  plt_disc_s_ud_D_afterc3_10->SetFillColor(d_color);
  //
  hs10->Add(plt_disc_s_ud_B_afterc3_10);
  hs10->Add(plt_disc_s_ud_C_afterc3_10);
  hs10->Add(plt_disc_s_ud_U_afterc3_10);
  hs10->Add(plt_disc_s_ud_D_afterc3_10);
  hs10->Add(plt_disc_s_ud_S_afterc3_10);
  hs10->Draw("hist");
  hs10->GetXaxis()->SetTitle("s/(s+u+d)");
  hs10->GetXaxis()->SetTitleSize(0.045);
  hs10->GetYaxis()->SetTitle("jets/0.02");
  hs10->GetYaxis()->SetTitleSize(0.045);
  // hs10->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  //hs10->GetYaxis()->SetRangeUser(0., 27000.);   // for regular scale
  hs10->SetMinimum(1e7);
  hs10->SetMaximum(1e12);
  hs10->Draw("hist");
  //
  TLatex* text10 = new TLatex();
  text10->SetNDC();
  text10->SetTextAlign(12);
  text10->SetTextFont(42);
  text10->SetTextSize(0.029);
  text10->DrawLatex(0.18, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text10->DrawLatex(0.18, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text10->DrawLatex(0.18, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text10->DrawLatex(0.18, 0.78, luminosity.c_str());
  text10->DrawLatex(0.18, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text10->DrawLatex(0.18, 0.7, "#bf{WP}: ");
  text10->DrawLatex(0.24, 0.7, "#it{s} vs #it{bc} (10% mistag)");
  //
  auto legend101 = new TLegend(0.80,0.68,0.93,0.89);
  legend101->AddEntry(plt_disc_s_ud_S_afterc3_10,"s-jets","f C");
  legend101->AddEntry(plt_disc_s_ud_D_afterc3_10,"d-jets","f C");
  legend101->AddEntry(plt_disc_s_ud_U_afterc3_10,"u-jets","f C");
  legend101->AddEntry(plt_disc_s_ud_C_afterc3_10,"c-jets","f C");
  legend101->AddEntry(plt_disc_s_ud_B_afterc3_10,"b-jets","f C");
  //legend101->AddEntry(plt_zmass_0,"Z #rightarrow Undefined","f C");
  legend101->SetBorderSize(0);
  legend101->SetTextAlign(22);
  legend101->SetTextSize(0.029);
  legend101->Draw();
  //

  TCanvas *c12 = new TCanvas("c12","",900,700);
  c12->SetLeftMargin(0.15);
  c12->SetRightMargin(0.05);
  c12->SetTopMargin(0.09);
  c12->SetBottomMargin(0.11);
  THStack *hs12 = new THStack("hs12","");
  //gStyle->SetPalette(kOcean);
  //
  plt_disc_s_ud_S_afterc3_01->SetFillColor(s_color);
  plt_disc_s_ud_B_afterc3_01->SetFillColor(b_color);
  plt_disc_s_ud_C_afterc3_01->SetFillColor(c_color);
  plt_disc_s_ud_U_afterc3_01->SetFillColor(u_color);
  plt_disc_s_ud_D_afterc3_01->SetFillColor(d_color);
  //
  hs12->Add(plt_disc_s_ud_B_afterc3_01);
  hs12->Add(plt_disc_s_ud_C_afterc3_01);
  hs12->Add(plt_disc_s_ud_U_afterc3_01);
  hs12->Add(plt_disc_s_ud_D_afterc3_01);
  hs12->Add(plt_disc_s_ud_S_afterc3_01);
  hs12->Draw("hist");
  hs12->GetXaxis()->SetTitle("s/(s+u+d)");
  hs12->GetXaxis()->SetTitleSize(0.045);
  hs12->GetYaxis()->SetTitle("jets/0.02");
  hs12->GetYaxis()->SetTitleSize(0.045);
  // hs12->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  //hs12->GetYaxis()->SetRangeUser(0., 27000.);   // for regular scale
  hs12->SetMinimum(1e7);
  hs12->SetMaximum(1e12);
  hs12->Draw("hist");
  //
  TLatex* text12 = new TLatex();
  text12->SetNDC();
  text12->SetTextAlign(12);
  text12->SetTextFont(42);
  text12->SetTextSize(0.029);
  text12->DrawLatex(0.18, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text12->DrawLatex(0.18, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text12->DrawLatex(0.18, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text12->DrawLatex(0.18, 0.78, luminosity.c_str());
  text12->DrawLatex(0.18, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text12->DrawLatex(0.18, 0.7, "#bf{WP}: ");
  text12->DrawLatex(0.24, 0.7, "#it{s} vs #it{bc} (1% mistag)");
  //
  auto legend121 = new TLegend(0.80,0.68,0.93,0.89);
  legend121->AddEntry(plt_disc_s_ud_S_afterc3_01,"s-jets","f C");
  legend121->AddEntry(plt_disc_s_ud_D_afterc3_01,"d-jets","f C");
  legend121->AddEntry(plt_disc_s_ud_U_afterc3_01,"u-jets","f C");
  legend121->AddEntry(plt_disc_s_ud_C_afterc3_01,"c-jets","f C");
  legend121->AddEntry(plt_disc_s_ud_B_afterc3_01,"b-jets","f C");
  //legend121->AddEntry(plt_zmass_0,"Z #rightarrow Undefined","f C");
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
  plt_disc_s_ud_S_afterc3_001->SetFillColor(s_color);
  plt_disc_s_ud_B_afterc3_001->SetFillColor(b_color);
  plt_disc_s_ud_C_afterc3_001->SetFillColor(c_color);
  plt_disc_s_ud_U_afterc3_001->SetFillColor(u_color);
  plt_disc_s_ud_D_afterc3_001->SetFillColor(d_color);
  //
  hs13->Add(plt_disc_s_ud_B_afterc3_001);
  hs13->Add(plt_disc_s_ud_C_afterc3_001);
  hs13->Add(plt_disc_s_ud_U_afterc3_001);
  hs13->Add(plt_disc_s_ud_D_afterc3_001);
  hs13->Add(plt_disc_s_ud_S_afterc3_001);
  hs13->Draw("hist");
  hs13->GetXaxis()->SetTitle("s/(s+u+d)");
  hs13->GetXaxis()->SetTitleSize(0.045);
  hs13->GetYaxis()->SetTitle("jets/0.02");
  hs13->GetYaxis()->SetTitleSize(0.045);
  // hs13->GetYaxis()->SetRangeUser(1., 2000000.); // for log scale
  //hs13->GetYaxis()->SetRangeUser(0., 27000.);   // for regular scale
  hs13->SetMinimum(1e7);
  hs13->SetMaximum(1e12);
  hs13->Draw("hist");
  //
  TLatex* text13 = new TLatex();
  text13->SetNDC();
  text13->SetTextAlign(12);
  text13->SetTextFont(42);
  text13->SetTextSize(0.029);
  text13->DrawLatex(0.18, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text13->DrawLatex(0.18, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text13->DrawLatex(0.18, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text13->DrawLatex(0.18, 0.78, luminosity.c_str());
  text13->DrawLatex(0.18, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text13->DrawLatex(0.18, 0.7, "#bf{WP}: ");
  text13->DrawLatex(0.24, 0.7, "#it{s} vs #it{bc} (0.1% mistag)");
  //
  auto legend131 = new TLegend(0.80,0.68,0.93,0.89);
  legend131->AddEntry(plt_disc_s_ud_S_afterc3_001,"s-jets","f C");
  legend131->AddEntry(plt_disc_s_ud_D_afterc3_001,"d-jets","f C");
  legend131->AddEntry(plt_disc_s_ud_U_afterc3_001,"u-jets","f C");
  legend131->AddEntry(plt_disc_s_ud_C_afterc3_001,"c-jets","f C");
  legend131->AddEntry(plt_disc_s_ud_B_afterc3_001,"b-jets","f C");
  //legend131->AddEntry(plt_zmass_0,"Z #rightarrow Undefined","f C");
  legend131->SetBorderSize(0);
  legend131->SetTextAlign(22);
  legend131->SetTextSize(0.029);
  legend131->Draw();

  // ###########################
  gSystem->mkdir("cms_colours/plots_11032025/", true); // create directory if doesn't exist already

  cout<<"Saving Histograms"<<endl;
  // c6->Print("cms_colours/plots_11032025/sVud_roc_sbc_001.pdf");
  // c6->Print("cms_colours/plots_11032025/sVud_roc_sbc_001.png");
  c6->SetLogy();
  c6->Print("cms_colours/plots_11032025/sVud_roc_sbc_log.pdf");
  c6->Print("cms_colours/plots_11032025/sVud_roc_sbc_log.png");
  //
  // c7->Print("cms_colours/plots_11032025/sVbc_roc.pdf");
  // c7->Print("cms_colours/plots_11032025/sVbc_roc.png");
  c7->SetLogy();
  c7->Print("cms_colours/plots_11032025/sVbc_roc_log.pdf");
  c7->Print("cms_colours/plots_11032025/sVbc_roc_log.png");
  //
  // c2->Print("cms_colours/plots_11032025/s_bc_disc_trueflav_afterc2_linear.pdf");
  // c2->Print("cms_colours/plots_11032025/s_bc_disc_trueflav_afterc2_linear.png");
  c2->SetLogy();
  c2->Print("cms_colours/plots_11032025/s_bc_disc_trueflav_afterc2.pdf");
  c2->Print("cms_colours/plots_11032025/s_bc_disc_trueflav_afterc2.png");
  //
  // c10->Print("cms_colours/plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_10_linear.pdf");
  // c10->Print("cms_colours/plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_10_linear.png");
  c10->SetLogy();
  c10->Print("cms_colours/plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_10.pdf");
  c10->Print("cms_colours/plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_10.png");
  //
  // c12->Print("cms_colours/plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_01_linear.pdf");
  // c12->Print("cms_colours/plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_01_linear.png");
  c12->SetLogy();
  c12->Print("cms_colours/plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_01.pdf");
  c12->Print("cms_colours/plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_01.png");
  //
  // c13->Print("cms_colours/plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_001_linear.pdf");
  // c13->Print("cms_colours/plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_001_linear.png");
  c13->SetLogy();
  c13->Print("cms_colours/plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_001.pdf");
  c13->Print("cms_colours/plots_11032025/s_ud_disc_trueflav_seqCuts_afterc3_001.png");

  h_cuts->Close();
  
  cout<<"files closed"<<endl;
  cout<<"DONE"<<endl;
  return -1;
}
