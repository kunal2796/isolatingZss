// efficiency plots with tagged samples. b vs c, c vs s, s vs ud

//#include <filesystem>
//#include <unistd.h>

#include <iostream>
#include <string>
#include <cmath>
#include <vector>

#include <TObject.h>
//#include <TTreeReader.h>
//#include <TTreeReaderValue.h>
#include "ROOT/RVec.hxx"
#include <TFile.h>
#include <TTree.h>

//#include <TH2I.h>
#include <TMath.h>
#include <TLorentzVector.h>
#include <TSystem.h>
//#include <TInterpreter.h>
#include <TTimeStamp.h>

#include <TCanvas.h>
#include <TH1F.h>
#include <THStack.h>
#include <TMultiGraph.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TLatex.h>
//#include <TBox.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <TStyle.h>
#include <TColor.h>

using namespace std;

int main()
{
  TFile* h_eff = new TFile("hists_eff.root", "READ");

  // Read Histograms
  TH1F* plt_disc_bVc_B = (TH1F*)h_eff->Get("h_disc_bVc_B");
  TH1F* plt_disc_bVc_C = (TH1F*)h_eff->Get("h_disc_bVc_C");
  //
  TH1F* plt_disc_cVs_S = (TH1F*)h_eff->Get("h_disc_cVs_S");
  TH1F* plt_disc_cVs_C = (TH1F*)h_eff->Get("h_disc_cVs_C");
  //
  TH1F* plt_disc_sVud_S = (TH1F*)h_eff->Get("h_disc_sVud_S");
  TH1F* plt_disc_sVud_U = (TH1F*)h_eff->Get("h_disc_sVud_U");
  TH1F* plt_disc_sVud_D = (TH1F*)h_eff->Get("h_disc_sVud_D");
  //
  TH1F* plt_pMag_B = (TH1F*)h_eff->Get("h_pMag_B");
  TH1F* plt_pMag_C = (TH1F*)h_eff->Get("h_pMag_C");
  TH1F* plt_pMag_S = (TH1F*)h_eff->Get("h_pMag_S");
  TH1F* plt_pMag_U = (TH1F*)h_eff->Get("h_pMag_U");
  TH1F* plt_pMag_D = (TH1F*)h_eff->Get("h_pMag_D");
  //
  TH1F* plt_theta_B = (TH1F*)h_eff->Get("h_theta_B");
  TH1F* plt_theta_C = (TH1F*)h_eff->Get("h_theta_C");
  TH1F* plt_theta_S = (TH1F*)h_eff->Get("h_theta_S");
  TH1F* plt_theta_U = (TH1F*)h_eff->Get("h_theta_U");
  TH1F* plt_theta_D = (TH1F*)h_eff->Get("h_theta_D");
  //
  TH1F* plt_pMag_B_afterTag = (TH1F*)h_eff->Get("h_pMag_B_afterTag");
  TH1F* plt_pMag_C_afterTag = (TH1F*)h_eff->Get("h_pMag_C_afterTag");
  TH1F* plt_pMag_S_afterTag = (TH1F*)h_eff->Get("h_pMag_S_afterTag");
  // TH1F* plt_pMag_U_afterTag = (TH1F*)h_eff->Get("h_pMag_U_afterTag");
  // TH1F* plt_pMag_D_afterTag = (TH1F*)h_eff->Get("h_pMag_D_afterTag");
  //
  TH1F* plt_theta_B_afterTag = (TH1F*)h_eff->Get("h_theta_B_afterTag");
  TH1F* plt_theta_C_afterTag = (TH1F*)h_eff->Get("h_theta_C_afterTag");
  TH1F* plt_theta_S_afterTag = (TH1F*)h_eff->Get("h_theta_S_afterTag");
  // TH1F* plt_theta_U_afterTag = (TH1F*)h_eff->Get("h_theta_U_afterTag");
  // TH1F* plt_theta_D_afterTag = (TH1F*)h_eff->Get("h_theta_D_afterTag");
  //
  TH1F* plt_pMag_B_afterTag_10 = (TH1F*)h_eff->Get("h_pMag_B_afterTag_10");
  TH1F* plt_pMag_C_afterTag_10 = (TH1F*)h_eff->Get("h_pMag_C_afterTag_10");
  TH1F* plt_pMag_S_afterTag_10 = (TH1F*)h_eff->Get("h_pMag_S_afterTag_10");
  // TH1F* plt_pMag_U_afterTag_10 = (TH1F*)h_eff->Get("h_pMag_U_afterTag_10");
  // TH1F* plt_pMag_D_afterTag = (TH1F*)h_eff->Get("h_pMag_D_afterTag");
  //
  TH1F* plt_theta_B_afterTag_10 = (TH1F*)h_eff->Get("h_theta_B_afterTag_10");
  TH1F* plt_theta_C_afterTag_10 = (TH1F*)h_eff->Get("h_theta_C_afterTag_10");
  TH1F* plt_theta_S_afterTag_10 = (TH1F*)h_eff->Get("h_theta_S_afterTag_10");
  // TH1F* plt_theta_U_afterTag = (TH1F*)h_eff->Get("h_theta_U_afterTag");
  // TH1F* plt_theta_D_afterTag = (TH1F*)h_eff->Get("h_theta_D_afterTag");
  //
  TGraph* plt_bVc  = (TGraph*)h_eff->Get("g_bVc");
  TGraph* plt_cVs  = (TGraph*)h_eff->Get("g_cVs");
  TGraph* plt_sVud = (TGraph*)h_eff->Get("g_sVud");
  //
  TGraphErrors* plt_bVc_eff_p  = (TGraphErrors*)h_eff->Get("g_bVc_eff_p");
  TGraphErrors* plt_cVs_eff_p  = (TGraphErrors*)h_eff->Get("g_cVs_eff_p");
  TGraphErrors* plt_sVud_eff_p = (TGraphErrors*)h_eff->Get("g_sVud_eff_p");
  //
  TGraphErrors* plt_bVc_eff_theta  = (TGraphErrors*)h_eff->Get("g_bVc_eff_theta");
  TGraphErrors* plt_cVs_eff_theta  = (TGraphErrors*)h_eff->Get("g_cVs_eff_theta");
  TGraphErrors* plt_sVud_eff_theta = (TGraphErrors*)h_eff->Get("g_sVud_eff_theta");
  //
  TGraphErrors* plt_bVc_eff_p_10  = (TGraphErrors*)h_eff->Get("g_bVc_eff_p_10");
  TGraphErrors* plt_cVs_eff_p_10  = (TGraphErrors*)h_eff->Get("g_cVs_eff_p_10");
  TGraphErrors* plt_sVud_eff_p_10 = (TGraphErrors*)h_eff->Get("g_sVud_eff_p_10");
  //
  TGraphErrors* plt_bVc_eff_theta_10  = (TGraphErrors*)h_eff->Get("g_bVc_eff_theta_10");
  TGraphErrors* plt_cVs_eff_theta_10  = (TGraphErrors*)h_eff->Get("g_cVs_eff_theta_10");
  TGraphErrors* plt_sVud_eff_theta_10 = (TGraphErrors*)h_eff->Get("g_sVud_eff_theta_10");
  //
  
  // float chosen_lumi = 100000; // fb-1 (approximating 6e12 Z events)
  float chosen_lumi = 125000; // fb-1 (approximating 6e12 Z events)
  int lumi_legend = chosen_lumi/1000; // For legends and directory names
  // float scale_factor = 150000/lum; // CAUTION: instead of using a common factor, scale every flavour properly
  // cout<<endl<<"Scaling by a factor of "<<scale_factor<<" to get the luminosity of "<<chosen_lumi<<" fb^-1"<<endl;
  //string luminosity = "#int L = "+to_string(chosen_lumi)+" fb^{-1}";
  // string luminosity = "L = 100 ab^{-1}";
  string luminosity = "L = 125 ab^{-1}";

  // Scaling to the chosen luminosity
  // float scale_factor = chosen_lumi/100000;
  // cout<<"scaling histograms..."<<endl;
  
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
  plt_disc_bVc_B->SetFillColor(b_color);
  plt_disc_bVc_C->SetFillColor(c_color);
  //
  hs1->Add(plt_disc_bVc_C);
  hs1->Add(plt_disc_bVc_B);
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
  legend1->AddEntry(plt_disc_bVc_B,"b-jets","f C");
  legend1->AddEntry(plt_disc_bVc_C,"c-jets","f C");
  //legend1->AddEntry(plt_zmass_0,"Z #rightarrow Undefined","f C");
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
  plt_disc_cVs_S->SetFillColor(s_color);
  plt_disc_cVs_C->SetFillColor(c_color);
  //
  hs2->Add(plt_disc_cVs_S);
  hs2->Add(plt_disc_cVs_C);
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
  legend2->AddEntry(plt_disc_cVs_C,"c-jets","f C");
  legend2->AddEntry(plt_disc_cVs_S,"s-jets","f C");
  //legend2->AddEntry(plt_zmass_0,"Z #rightarrow Undefined","f C");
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
  plt_disc_sVud_S->SetFillColor(s_color);
  plt_disc_sVud_U->SetFillColor(u_color);
  plt_disc_sVud_D->SetFillColor(d_color);
  //
  // plt_disc_sVud_S->SetLineColor(s_color);
  // plt_disc_sVud_U->SetLineColor(u_color);
  // plt_disc_sVud_D->SetLineColor(d_color);
  // //
  // plt_disc_sVud_S->SetLineWidth(3);
  // plt_disc_sVud_U->SetLineWidth(3);
  // plt_disc_sVud_D->SetLineWidth(3);
  //
  hs3->Add(plt_disc_sVud_U);
  hs3->Add(plt_disc_sVud_D);
  hs3->Add(plt_disc_sVud_S);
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
  legend3->AddEntry(plt_disc_sVud_S,"s-jets","f C");
  legend3->AddEntry(plt_disc_sVud_D,"d-jets","f C");
  legend3->AddEntry(plt_disc_sVud_U,"u-jets","f C");
  //legend3->AddEntry(plt_zmass_0,"Z #rightarrow Undefined","f C");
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
  plt_pMag_S->GetXaxis()->SetTitle("|p| [GeV]");
  plt_pMag_S->GetXaxis()->SetTitleSize(0.045);
  plt_pMag_S->GetYaxis()->SetTitle("Yield (Jets)");
  plt_pMag_S->GetYaxis()->SetTitleSize(0.045);
  plt_pMag_S->SetTitle("");
  plt_pMag_S->Draw("hist");
  plt_pMag_C->Draw("hist SAME");
  plt_pMag_B->Draw("hist SAME");
  plt_pMag_U->Draw("hist SAME");
  plt_pMag_D->Draw("hist SAME");
  plt_pMag_S->SetStats(0);
  //
  plt_pMag_B->SetLineColor(b_color);
  plt_pMag_C->SetLineColor(c_color);
  plt_pMag_S->SetLineColor(s_color);
  plt_pMag_U->SetLineColor(u_color);
  plt_pMag_D->SetLineColor(d_color);
  //
  plt_pMag_B->SetLineWidth(2);
  plt_pMag_C->SetLineWidth(2);
  plt_pMag_S->SetLineWidth(2);
  plt_pMag_U->SetLineWidth(2);
  plt_pMag_D->SetLineWidth(2);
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
  legend4->AddEntry(plt_pMag_B,"Z #rightarrow b#bar{b}","l C");
  legend4->AddEntry(plt_pMag_C,"Z #rightarrow c#bar{c}","l C");
  legend4->AddEntry(plt_pMag_S,"Z #rightarrow s#bar{s}","l C");
  legend4->AddEntry(plt_pMag_U,"Z #rightarrow u#bar{u}","l C");
  legend4->AddEntry(plt_pMag_D,"Z #rightarrow d#bar{d}","l C");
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
  plt_theta_S->GetXaxis()->SetTitle("#theta");
  plt_theta_S->GetXaxis()->SetTitleSize(0.045);
  plt_theta_S->GetYaxis()->SetTitle("Yield (Jets)");
  plt_theta_S->GetYaxis()->SetTitleSize(0.045);
  plt_theta_S->SetTitle("");
  plt_theta_S->Draw("hist");
  plt_theta_C->Draw("hist SAME");
  plt_theta_B->Draw("hist SAME");
  plt_theta_U->Draw("hist SAME");
  plt_theta_D->Draw("hist SAME");
  plt_theta_S->SetStats(0);
  //
  plt_theta_B->SetLineColor(b_color);
  plt_theta_C->SetLineColor(c_color);
  plt_theta_S->SetLineColor(s_color);
  plt_theta_U->SetLineColor(u_color);
  plt_theta_D->SetLineColor(d_color);
  //
  plt_theta_B->SetLineWidth(2);
  plt_theta_C->SetLineWidth(2);
  plt_theta_S->SetLineWidth(2);
  plt_theta_U->SetLineWidth(2);
  plt_theta_D->SetLineWidth(2);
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
  legend5->AddEntry(plt_theta_B,"Z #rightarrow b#bar{b}","l C");
  legend5->AddEntry(plt_theta_C,"Z #rightarrow c#bar{c}","l C");
  legend5->AddEntry(plt_theta_S,"Z #rightarrow s#bar{s}","l C");
  legend5->AddEntry(plt_theta_U,"Z #rightarrow u#bar{u}","l C");
  legend5->AddEntry(plt_theta_D,"Z #rightarrow d#bar{d}","l C");
  legend5->SetBorderSize(0);
  legend5->SetTextAlign(22);
  legend5->SetTextSize(0.029);
  legend5->Draw();
  //

  // cout<<"scaling histograms..."<<endl;
  // plt_pMag_B->Scale(1./plt_pMag_B->Integral(), "width");
  // plt_pMag_C->Scale(1./plt_pMag_C->Integral(), "width");
  // plt_pMag_S->Scale(1./plt_pMag_S->Integral(), "width");
  // plt_pMag_B_afterTag->Scale(1./plt_pMag_B_afterTag->Integral(), "width");
  // plt_pMag_C_afterTag->Scale(1./plt_pMag_C_afterTag->Integral(), "width");
  // plt_pMag_S_afterTag->Scale(1./plt_pMag_S_afterTag->Integral(), "width");
  
  TCanvas *c6 = new TCanvas("c6","FCC-ee Delphes Simulation",700,700);
  c6->SetLeftMargin(0.15);
  c6->SetRightMargin(0.05);
  c6->SetTopMargin(0.09);
  c6->SetBottomMargin(0.11);
  //
  plt_pMag_S->GetXaxis()->SetTitle("|p| [GeV]");
  plt_pMag_S->GetXaxis()->SetTitleSize(0.045);
  plt_pMag_S->GetYaxis()->SetTitle("Yield (Jets)");
  plt_pMag_S->GetYaxis()->SetTitleSize(0.045);
  plt_pMag_S->SetTitle("");
  plt_pMag_S->Draw("hist");
  plt_pMag_S_afterTag->Draw("hist SAME");
  plt_pMag_S->SetStats(0);
  //
  plt_pMag_S->SetLineColor(b_color);
  plt_pMag_S_afterTag->SetLineColor(d_color);
  //
  plt_pMag_S_afterTag->SetFillColor(d_color);
  //
  plt_pMag_S->SetLineWidth(2);
  plt_pMag_S_afterTag->SetLineWidth(2);
  //
  TLatex* text6 = new TLatex();
  text6->SetNDC();
  text6->SetTextAlign(12);
  text6->SetTextFont(42);
  text6->SetTextSize(0.029);
  text6->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text6->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text6->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text6->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text6->DrawLatex(0.19, 0.73, "#bf{WP:} #it{s} vs #it{ud} (1% mistag)");
  //
  //  auto legend6 = new TLegend(0.8,0.68,0.93,0.89);
  auto legend6 = new TLegend(0.19,0.6,0.48,0.68);
  legend6->AddEntry(plt_pMag_S,"s-jets (before tag)","l");
  legend6->AddEntry(plt_pMag_S_afterTag,"s-jets (after tag)","f");
  legend6->SetBorderSize(1);
  //  legend6->SetTextAlign(22);
  legend6->SetTextSize(0.029);
  legend6->Draw();
  //

  TCanvas *c7 = new TCanvas("c7","FCC-ee Delphes Simulation",700,700);
  c7->SetLeftMargin(0.15);
  c7->SetRightMargin(0.05);
  c7->SetTopMargin(0.09);
  c7->SetBottomMargin(0.11);
  //
  plt_pMag_B->GetXaxis()->SetTitle("|p| [GeV]");
  plt_pMag_B->GetXaxis()->SetTitleSize(0.045);
  plt_pMag_B->GetYaxis()->SetTitle("Yield (Jets)");
  plt_pMag_B->GetYaxis()->SetTitleSize(0.045);
  plt_pMag_B->SetTitle("");
  plt_pMag_B->Draw("hist");
  plt_pMag_B_afterTag->Draw("hist SAME");
  plt_pMag_B->SetStats(0);
  //
  plt_pMag_B->SetLineColor(b_color);
  plt_pMag_B_afterTag->SetLineColor(d_color);
  //
  plt_pMag_B_afterTag->SetFillColor(d_color);
  //
  plt_pMag_B->SetLineWidth(2);
  plt_pMag_B_afterTag->SetLineWidth(2);
  //
  TLatex* text7 = new TLatex();
  text7->SetNDC();
  text7->SetTextAlign(12);
  text7->SetTextFont(42);
  text7->SetTextSize(0.029);
  text7->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text7->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text7->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text7->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text7->DrawLatex(0.19, 0.73, "#bf{WP:} #it{b} vs #it{c} (1% mistag)");
  //
  auto legend7 = new TLegend(0.19,0.6,0.48,0.68);
  legend7->AddEntry(plt_pMag_S,"b-jets (before tag)","l");
  legend7->AddEntry(plt_pMag_S_afterTag,"b-jets (after tag)","f");
  legend7->SetBorderSize(1);
  //  legend7->SetTextAlign(22);
  legend7->SetTextSize(0.029);
  legend7->Draw();
  //

  TCanvas *c8 = new TCanvas("c8","FCC-ee Delphes Simulation",700,700);
  c8->SetLeftMargin(0.15);
  c8->SetRightMargin(0.05);
  c8->SetTopMargin(0.09);
  c8->SetBottomMargin(0.11);
  //
  plt_pMag_C->GetXaxis()->SetTitle("|p| [GeV]");
  plt_pMag_C->GetXaxis()->SetTitleSize(0.045);
  plt_pMag_C->GetYaxis()->SetTitle("Yield (Jets)");
  plt_pMag_C->GetYaxis()->SetTitleSize(0.045);
  plt_pMag_C->SetTitle("");
  plt_pMag_C->Draw("hist");
  plt_pMag_C_afterTag->Draw("hist SAME");
  plt_pMag_C->SetStats(0);
  //
  plt_pMag_C->SetLineColor(b_color);
  plt_pMag_C_afterTag->SetLineColor(d_color);
  //
  plt_pMag_C_afterTag->SetFillColor(d_color);
  //
  plt_pMag_C->SetLineWidth(2);
  plt_pMag_C_afterTag->SetLineWidth(2);
  //
  TLatex* text8 = new TLatex();
  text8->SetNDC();
  text8->SetTextAlign(12);
  text8->SetTextFont(42);
  text8->SetTextSize(0.029);
  text8->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text8->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text8->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text8->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text8->DrawLatex(0.19, 0.73, "#bf{WP:} #it{c} vs #it{s} (1% mistag)");
  //
  auto legend8 = new TLegend(0.19,0.6,0.48,0.68);
  legend8->AddEntry(plt_pMag_S,"c-jets (before tag)","l");
  legend8->AddEntry(plt_pMag_S_afterTag,"c-jets (after tag)","f");
  legend8->SetBorderSize(1);
  //  legend8->SetTextAlign(22);
  legend8->SetTextSize(0.029);
  legend8->Draw();
  //

  TCanvas *c9 = new TCanvas("c9","FCC-ee Delphes Simulation",700,700);
  c9->SetLeftMargin(0.15);
  c9->SetRightMargin(0.05);
  c9->SetTopMargin(0.09);
  c9->SetBottomMargin(0.11);
  //
  plt_theta_S->GetXaxis()->SetTitle("#theta");
  plt_theta_S->GetXaxis()->SetTitleSize(0.045);
  plt_theta_S->GetYaxis()->SetTitle("Yield (Jets)");
  plt_theta_S->GetYaxis()->SetTitleSize(0.045);
  plt_theta_S->SetTitle("");
  plt_theta_S->Draw("hist");
  plt_theta_S_afterTag->Draw("hist SAME");
  plt_theta_S->SetStats(0);
  //
  plt_theta_S->SetAxisRange(0,820000,"Y");
  //
  plt_theta_S->SetLineColor(b_color);
  plt_theta_S_afterTag->SetLineColor(d_color);
  //
  plt_theta_S_afterTag->SetFillColor(d_color);
  //
  plt_theta_S->SetLineWidth(2);
  plt_theta_S_afterTag->SetLineWidth(2);
  //
  TLatex* text9 = new TLatex();
  text9->SetNDC();
  text9->SetTextAlign(12);
  text9->SetTextFont(42);
  text9->SetTextSize(0.029);
  text9->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text9->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text9->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text9->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text9->DrawLatex(0.19, 0.73, "#bf{WP:} #it{s} vs #it{ud} (1% mistag)");
  //
  //  auto legend9 = new TLegend(0.8,0.68,0.93,0.89);
  auto legend9 = new TLegend(0.19,0.6,0.48,0.68);
  legend9->AddEntry(plt_theta_S,"s-jets (before tag)","l");
  legend9->AddEntry(plt_theta_S_afterTag,"s-jets (after tag)","f");
  legend9->SetBorderSize(1);
  //  legend9->SetTextAlign(22);
  legend9->SetTextSize(0.029);
  legend9->Draw();
  //

  TCanvas *c10 = new TCanvas("c10","FCC-ee Delphes Simulation",700,700);
  c10->SetLeftMargin(0.15);
  c10->SetRightMargin(0.05);
  c10->SetTopMargin(0.09);
  c10->SetBottomMargin(0.11);
  //
  plt_theta_B->GetXaxis()->SetTitle("#theta");
  plt_theta_B->GetXaxis()->SetTitleSize(0.045);
  plt_theta_B->GetYaxis()->SetTitle("Yield (Jets)");
  plt_theta_B->GetYaxis()->SetTitleSize(0.045);
  plt_theta_B->SetTitle("");
  plt_theta_B->Draw("hist");
  plt_theta_B_afterTag->Draw("hist SAME");
  plt_theta_B->SetStats(0);
  //
  plt_theta_B->SetAxisRange(0,780000,"Y");
  //
  plt_theta_B->SetLineColor(b_color);
  plt_theta_B_afterTag->SetLineColor(d_color);
  //
  plt_theta_B_afterTag->SetFillColor(d_color);
  //
  plt_theta_B->SetLineWidth(2);
  plt_theta_B_afterTag->SetLineWidth(2);
  //
  TLatex* text10 = new TLatex();
  text10->SetNDC();
  text10->SetTextAlign(12);
  text10->SetTextFont(42);
  text10->SetTextSize(0.029);
  text10->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text10->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text10->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text10->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text10->DrawLatex(0.19, 0.73, "#bf{WP:} #it{b} vs #it{c} (1% mistag)");
  //
  auto legend10 = new TLegend(0.19,0.6,0.48,0.68);
  legend10->AddEntry(plt_theta_S,"b-jets (before tag)","l");
  legend10->AddEntry(plt_theta_S_afterTag,"b-jets (after tag)","f");
  legend10->SetBorderSize(1);
  //  legend10->SetTextAlign(22);
  legend10->SetTextSize(0.029);
  legend10->Draw();
  //

  TCanvas *c11 = new TCanvas("c11","FCC-ee Delphes Simulation",700,700);
  c11->SetLeftMargin(0.15);
  c11->SetRightMargin(0.05);
  c11->SetTopMargin(0.09);
  c11->SetBottomMargin(0.11);
  //
  plt_theta_C->GetXaxis()->SetTitle("#theta");
  plt_theta_C->GetXaxis()->SetTitleSize(0.045);
  plt_theta_C->GetYaxis()->SetTitle("Yield (Jets)");
  plt_theta_C->GetYaxis()->SetTitleSize(0.045);
  plt_theta_C->SetTitle("");
  plt_theta_C->Draw("hist");
  plt_theta_C_afterTag->Draw("hist SAME");
  plt_theta_C->SetStats(0);
  //
  plt_theta_C->SetAxisRange(0,780000,"Y");
  //
  plt_theta_C->SetLineColor(b_color);
  plt_theta_C_afterTag->SetLineColor(d_color);
  //
  plt_theta_C_afterTag->SetFillColor(d_color);
  //
  plt_theta_C->SetLineWidth(2);
  plt_theta_C_afterTag->SetLineWidth(2);
  //
  TLatex* text11 = new TLatex();
  text11->SetNDC();
  text11->SetTextAlign(12);
  text11->SetTextFont(42);
  text11->SetTextSize(0.029);
  text11->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text11->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text11->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text11->DrawLatex(0.19, 0.77, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text11->DrawLatex(0.19, 0.73, "#bf{WP:} #it{c} vs #it{s} (1% mistag)");
  //
  auto legend11 = new TLegend(0.19,0.6,0.48,0.68);
  legend11->AddEntry(plt_theta_S,"c-jets (before tag)","l");
  legend11->AddEntry(plt_theta_S_afterTag,"c-jets (after tag)","f");
  legend11->SetBorderSize(1);
  //  legend11->SetTextAlign(22);
  legend11->SetTextSize(0.029);
  legend11->Draw();
  //

  //
  TCanvas *c_bVc = new TCanvas("c_bVc","",800,700);
  gPad->SetGrid();
  plt_bVc->SetTitle("b V c (b/(b+c));Signal Efficiency (#epsilon_{b});Background Efficiency (#epsilon_{c})");
  plt_bVc->Draw("AC");
  //

  TCanvas *c_cVs = new TCanvas("c_cVs","",800,700);
  gPad->SetGrid();
  plt_cVs->SetTitle("c V s (c/(c+s));Signal Efficiency (#epsilon_{c});Background Efficiency (#epsilon_{s})");
  plt_cVs->Draw("AC");
  //

  TCanvas *c_sVud = new TCanvas("c_sVud","",800,700);
  gPad->SetGrid();
  plt_sVud->SetTitle("s V ud (s/(s+u+d));Signal Efficiency (#epsilon_{s});Background Efficiency (#epsilon_{ud})");
  plt_sVud->Draw("AC");
  //

  //
  TCanvas *c_bVc_eff_p = new TCanvas("c_bVc_eff_p","",900,700);
  gPad->SetGrid();
  TMultiGraph *mg_bVc = new TMultiGraph();
  plt_bVc_eff_p->SetMarkerStyle(8);
  plt_bVc_eff_p->SetMarkerSize(0.8);
  plt_bVc_eff_p->SetMarkerColor(kBlue);
  plt_bVc_eff_p->SetMinimum(0.);
  plt_bVc_eff_p->SetMaximum(1.4);
  plt_bVc_eff_p->SetTitle(";jet |p| [GeV];Signal Efficiency (#epsilon_{b});");
  // plt_bVc_eff_p->Draw("AP");
  plt_bVc_eff_p_10->SetMarkerStyle(21);
  plt_bVc_eff_p_10->SetMarkerSize(0.8);
  plt_bVc_eff_p_10->SetMarkerColor(kRed);
  // plt_bVc_eff_p_10->Draw("AP SAME");
  //
  mg_bVc->Add(plt_bVc_eff_p);
  mg_bVc->Add(plt_bVc_eff_p_10);
  // mg_bVc->SetMaximum(1.4);
  mg_bVc->SetTitle(";jet |p| [GeV];Signal Efficiency (#epsilon_{b});");
  mg_bVc->GetYaxis()->SetRangeUser(0.,1.4);
  mg_bVc->GetXaxis()->SetRangeUser(18.,56.);
  mg_bVc->Draw("AP");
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
  text_bVc_eff_p->DrawLatex(0.16, 0.72, "#bf{WP:} #it{b} vs #it{c}");
  //
  auto legend_bVc_eff_p = new TLegend(0.18,0.35,0.44,0.42);
  legend_bVc_eff_p->AddEntry(plt_bVc_eff_p_10,"#bf{10%} mistag","lp");
  legend_bVc_eff_p->AddEntry(plt_bVc_eff_p,"#bf{1%} mistag","lp");
  legend_bVc_eff_p->SetBorderSize(0);
  //  legend_bVc_eff_p->SetTextAlign(22);
  legend_bVc_eff_p->SetTextSize(0.029);
  legend_bVc_eff_p->Draw();
  //
  // TBox* box_bVc_eff_p = new TBox(0.14,0.7,0.65,0.89);
  // box_bVc_eff_p->SetFillColor(kWhite);
  // box_bVc_eff_p->SetFillStyle(1001);
  // box_bVc_eff_p->Draw("l");
  //
  
  TCanvas *c_cVs_eff_p = new TCanvas("c_cVs_eff_p","",900,700);
  gPad->SetGrid();
  TMultiGraph *mg_cVs = new TMultiGraph();
  plt_cVs_eff_p->SetMarkerStyle(8);
  plt_cVs_eff_p->SetMarkerSize(0.8);
  plt_cVs_eff_p->SetMarkerColor(kBlue);
  plt_cVs_eff_p->SetMinimum(0.);
  plt_cVs_eff_p->SetMaximum(1.4);
  plt_cVs_eff_p->SetTitle(";jet |p| [GeV];Signal Efficiency (#epsilon_{c});");
  // plt_cVs_eff_p->Draw("AP");
  plt_cVs_eff_p_10->SetMarkerStyle(21);
  plt_cVs_eff_p_10->SetMarkerSize(0.8);
  plt_cVs_eff_p_10->SetMarkerColor(kRed);
  // plt_cVs_eff_p_10->Draw("AP SAME");
  //
  mg_cVs->Add(plt_cVs_eff_p);
  mg_cVs->Add(plt_cVs_eff_p_10);
  // mg_cVs->SetMaximum(1.4);
  mg_cVs->SetTitle(";jet |p| [GeV];Signal Efficiency (#epsilon_{c});");
  mg_cVs->GetYaxis()->SetRangeUser(0.,1.4);
  mg_cVs->GetXaxis()->SetRangeUser(18.,56.);
  mg_cVs->Draw("AP");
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
  text_cVs_eff_p->DrawLatex(0.16, 0.72, "#bf{WP:} #it{c} vs #it{s}");
  //
  auto legend_cVs_eff_p = new TLegend(0.18,0.35,0.44,0.42);
  legend_cVs_eff_p->AddEntry(plt_cVs_eff_p_10,"#bf{10%} mistag","lp");
  legend_cVs_eff_p->AddEntry(plt_cVs_eff_p,"#bf{1%} mistag","lp");
  legend_cVs_eff_p->SetBorderSize(0);
  //  legend_cVs_eff_p->SetTextAlign(22);
  legend_cVs_eff_p->SetTextSize(0.029);
  legend_cVs_eff_p->Draw();
  //

  TCanvas *c_sVud_eff_p = new TCanvas("c_sVud_eff_p","",900,700);
  gPad->SetGrid();
  TMultiGraph *mg_sVud = new TMultiGraph();
  plt_sVud_eff_p->SetMarkerStyle(8);
  plt_sVud_eff_p->SetMarkerSize(0.8);
  plt_sVud_eff_p->SetMarkerColor(kBlue);
  plt_sVud_eff_p->SetMinimum(0.);
  plt_sVud_eff_p->SetMaximum(0.35);
  plt_sVud_eff_p->SetTitle(";jet |p| [GeV];Signal Efficiency (#epsilon_{s});");
  // plt_sVud_eff_p->Draw("AP");
  plt_sVud_eff_p_10->SetMarkerStyle(21);
  plt_sVud_eff_p_10->SetMarkerSize(0.8);
  plt_sVud_eff_p_10->SetMarkerColor(kRed);
  //
  mg_sVud->Add(plt_sVud_eff_p);
  mg_sVud->Add(plt_sVud_eff_p_10);
  // mg_sVud->SetMaximum(0.9);
  mg_sVud->SetTitle(";jet |p| [GeV];Signal Efficiency (#epsilon_{s6});");
  mg_sVud->GetYaxis()->SetRangeUser(0.,0.9);
  mg_sVud->GetXaxis()->SetRangeUser(18.,56.);
  mg_sVud->Draw("AP");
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
  text_sVud_eff_p->DrawLatex(0.16, 0.72, "#bf{WP:} #it{s} vs #it{ud}");
  //
  auto legend_sVud_eff_p = new TLegend(0.6,0.73,0.84,0.8);
  legend_sVud_eff_p->AddEntry(plt_sVud_eff_p_10,"#bf{10%} mistag","lp");
  legend_sVud_eff_p->AddEntry(plt_sVud_eff_p,"#bf{1%} mistag","lp");
  legend_sVud_eff_p->SetBorderSize(0);
  //  legend_sVud_eff_p->SetTextAlign(22);
  legend_sVud_eff_p->SetTextSize(0.029);
  legend_sVud_eff_p->Draw();
  //

  //
  TCanvas *c_bVc_eff_theta = new TCanvas("c_bVc_eff_theta","",900,700);
  gPad->SetGrid();
  TMultiGraph *mg_bVc_theta = new TMultiGraph();
  plt_bVc_eff_theta->SetMarkerStyle(8);
  plt_bVc_eff_theta->SetMarkerSize(0.8);
  plt_bVc_eff_theta->SetMarkerColor(kBlue);
  plt_bVc_eff_theta->SetMinimum(0.5);
  plt_bVc_eff_theta->SetMaximum(1.2);
  plt_bVc_eff_theta->SetTitle(";#theta;Signal Efficiency (#epsilon_{b});");
  // plt_bVc_eff_theta->Draw("AP");
  plt_bVc_eff_theta_10->SetMarkerStyle(21);
  plt_bVc_eff_theta_10->SetMarkerSize(0.8);
  plt_bVc_eff_theta_10->SetMarkerColor(kRed);
  //
  mg_bVc_theta->Add(plt_bVc_eff_theta);
  mg_bVc_theta->Add(plt_bVc_eff_theta_10);
  // mg_bVc_theta->SetMaximum(1.4);
  // mg_bVc_theta->SetMinimum(0.2);
  mg_bVc_theta->SetTitle(";#theta;Signal Efficiency (#epsilon_{b});");
  mg_bVc_theta->GetYaxis()->SetRangeUser(0.,1.4);
  mg_bVc_theta->GetXaxis()->SetRangeUser(0.,3.14);
  mg_bVc_theta->Draw("AP");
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
  text_bVc_eff_theta->DrawLatex(0.16, 0.72, "#bf{WP:} #it{b} vs #it{c}");
  //
  auto legend_bVc_eff_theta = new TLegend(0.22,0.35,0.47,0.42);
  legend_bVc_eff_theta->AddEntry(plt_bVc_eff_theta_10,"#bf{10%} mistag","lp");
  legend_bVc_eff_theta->AddEntry(plt_bVc_eff_theta,"#bf{1%} mistag","lp");
  legend_bVc_eff_theta->SetBorderSize(0);
  //  legend_bVc_eff_theta->SetTextAlign(22);
  legend_bVc_eff_theta->SetTextSize(0.029);
  legend_bVc_eff_theta->Draw();
  //

  TCanvas *c_cVs_eff_theta = new TCanvas("c_cVs_eff_theta","",900,700);
  gPad->SetGrid();
  TMultiGraph *mg_cVs_theta = new TMultiGraph();
  plt_cVs_eff_theta->SetMarkerStyle(8);
  plt_cVs_eff_theta->SetMarkerSize(0.8);
  plt_cVs_eff_theta->SetMarkerColor(kBlue);
  plt_cVs_eff_theta->SetMinimum(0.4);
  plt_cVs_eff_theta->SetMaximum(1.);
  plt_cVs_eff_theta->SetTitle(";#theta;Signal Efficiency (#epsilon_{c});");
  // plt_cVs_eff_theta->Draw("AP");
  plt_cVs_eff_theta_10->SetMarkerStyle(21);
  plt_cVs_eff_theta_10->SetMarkerSize(0.8);
  plt_cVs_eff_theta_10->SetMarkerColor(kRed);
  //
  mg_cVs_theta->Add(plt_cVs_eff_theta);
  mg_cVs_theta->Add(plt_cVs_eff_theta_10);
  // mg_cVs_theta->SetMaximum(1.4);
  // mg_cVs_theta->SetMinimum(0.2);
  mg_cVs_theta->SetTitle(";#theta;Signal Efficiency (#epsilon_{c});");
  mg_cVs_theta->GetYaxis()->SetRangeUser(0.,1.4);
  mg_cVs_theta->GetXaxis()->SetRangeUser(0.,3.14);
  mg_cVs_theta->Draw("AP");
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
  text_cVs_eff_theta->DrawLatex(0.16, 0.72, "#bf{WP:} #it{c} vs #it{s}");
  //
  auto legend_cVs_eff_theta = new TLegend(0.22,0.35,0.47,0.42);
  legend_cVs_eff_theta->AddEntry(plt_cVs_eff_theta_10,"#bf{10%} mistag","lp");
  legend_cVs_eff_theta->AddEntry(plt_cVs_eff_theta,"#bf{1%} mistag","lp");
  legend_cVs_eff_theta->SetBorderSize(0);
  //  legend_cVs_eff_theta->SetTextAlign(22);
  legend_cVs_eff_theta->SetTextSize(0.029);
  legend_cVs_eff_theta->Draw();
  //

  TCanvas *c_sVud_eff_theta = new TCanvas("c_sVud_eff_theta","",900,700);
  gPad->SetGrid();
  TMultiGraph *mg_sVud_theta = new TMultiGraph();
  plt_sVud_eff_theta->SetMarkerStyle(8);
  plt_sVud_eff_theta->SetMarkerSize(0.8);
  plt_sVud_eff_theta->SetMarkerColor(kBlue);
  plt_sVud_eff_theta->SetMinimum(0.);
  plt_sVud_eff_theta->SetMaximum(0.2);
  plt_sVud_eff_theta->SetTitle(";#theta;Signal Efficiency (#epsilon_{s});");
  // plt_sVud_eff_theta->Draw("AP");
  plt_sVud_eff_theta_10->SetMarkerStyle(21);
  plt_sVud_eff_theta_10->SetMarkerSize(0.8);
  plt_sVud_eff_theta_10->SetMarkerColor(kRed);
  //
  mg_sVud_theta->Add(plt_sVud_eff_theta);
  mg_sVud_theta->Add(plt_sVud_eff_theta_10);
  // mg_sVud_theta->SetMaximum(0.9);
  // mg_sVud_theta->SetMinimum(0.05);
  mg_sVud_theta->SetTitle(";#theta;Signal Efficiency (#epsilon_{s});");
  mg_sVud_theta->GetYaxis()->SetRangeUser(0.,0.9);
  mg_sVud_theta->GetXaxis()->SetRangeUser(0.,3.14);
  mg_sVud_theta->Draw("AP");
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
  text_sVud_eff_theta->DrawLatex(0.16, 0.72, "#bf{WP:} #it{s} vs #it{ud}");
  //
  auto legend_sVud_eff_theta = new TLegend(0.65,0.735,0.86,0.805);
  legend_sVud_eff_theta->AddEntry(plt_sVud_eff_theta_10,"#bf{10%} mistag","lp");
  legend_sVud_eff_theta->AddEntry(plt_sVud_eff_theta,"#bf{1%} mistag","lp");
  legend_sVud_eff_theta->SetBorderSize(0);
  //  legend_sVud_eff_theta->SetTextAlign(22);
  legend_sVud_eff_theta->SetTextSize(0.029);
  legend_sVud_eff_theta->Draw();
  //
   
  //
  TTimeStamp now;
  int date = now.GetDate();
  // int time = now.GetTime();
  // string samay = to_string(time);
  // if(samay.length()<6)
  //   {
  //     samay = "0"+samay;
  //   }
  //  string directoryPath = "./plots_eff_"+to_string(lumi_legend)+"ab_"+to_string(date)+"_"+samay+"/";
  //  string directoryPath = "./plots_eff_"+to_string(date)+"/";
  string directoryPath = "./plots_eff_260624/";
  gSystem->mkdir(directoryPath.c_str(), true); // create directory if doesn't exist already
  //
  cout<<"Saving Histograms"<<endl;
  c1->Print("plots_eff_260624/bVc_disc_trueflav_linear.pdf");
  c1->Print("plots_eff_260624/bVc_disc_trueflav_linear.png");
  c1->SetLogy();
  c1->Print("plots_eff_260624/bVc_disc_trueflav.pdf");
  c1->Print("plots_eff_260624/bVc_disc_trueflav.png");
  //
  c2->Print("plots_eff_260624/cVs_disc_trueflav_linear.pdf");
  c2->Print("plots_eff_260624/cVs_disc_trueflav_linear.png");
  c2->SetLogy();
  c2->Print("plots_eff_260624/cVs_disc_trueflav.pdf");
  c2->Print("plots_eff_260624/cVs_disc_trueflav.png");
  //
  c3->Print("plots_eff_260624/sVud_disc_trueflav_linear.pdf");
  c3->Print("plots_eff_260624/sVud_disc_trueflav_linear.png");
  c3->SetLogy();
  c3->Print("plots_eff_260624/sVud_disc_trueflav.pdf");
  c3->Print("plots_eff_260624/sVud_disc_trueflav.png");
  //
  c4->Print("plots_eff_260624/pMag_trueflav.pdf");
  c4->Print("plots_eff_260624/pMag_trueflav.png");
  c4->SetLogy();
  c4->Print("plots_eff_260624/pMag_trueflav_log.pdf");
  c4->Print("plots_eff_260624/pMag_trueflav_log.png");
  //
  c5->Print("plots_eff_260624/theta_trueflav.pdf");
  c5->Print("plots_eff_260624/theta_trueflav.png");
  c5->SetLogy();
  c5->Print("plots_eff_260624/theta_trueflav_log.pdf");
  c5->Print("plots_eff_260624/theta_trueflav_log.png");
  //
  c6->Print("plots_eff_260624/pMag_sVud_beforeafterTag.pdf");
  c6->Print("plots_eff_260624/pMag_sVud_beforeafterTag.png");
  c6->SetLogy();
  c6->Print("plots_eff_260624/pMag_sVud_beforeafterTag_log.pdf");
  c6->Print("plots_eff_260624/pMag_sVud_beforeafterTag_log.png");
  //
  c7->Print("plots_eff_260624/pMag_bVc_beforeafterTag.pdf");
  c7->Print("plots_eff_260624/pMag_bVc_beforeafterTag.png");
  c7->SetLogy();
  c7->Print("plots_eff_260624/pMag_bVc_beforeafterTag_log.pdf");
  c7->Print("plots_eff_260624/pMag_bVc_beforeafterTag_log.png");
  //
  c8->Print("plots_eff_260624/pMag_cVs_beforeafterTag.pdf");
  c8->Print("plots_eff_260624/pMag_cVs_beforeafterTag.png");
  c8->SetLogy();
  c8->Print("plots_eff_260624/pMag_cVs_beforeafterTag_log.pdf");
  c8->Print("plots_eff_260624/pMag_cVs_beforeafterTag_log.png");
  //
  c9->Print("plots_eff_260624/theta_sVud_beforeafterTag.pdf");
  c9->Print("plots_eff_260624/theta_sVud_beforeafterTag.png");
  c9->SetLogy();
  c9->Print("plots_eff_260624/theta_sVud_beforeafterTag_log.pdf");
  c9->Print("plots_eff_260624/theta_sVud_beforeafterTag_log.png");
  //
  c10->Print("plots_eff_260624/theta_bVc_beforeafterTag.pdf");
  c10->Print("plots_eff_260624/theta_bVc_beforeafterTag.png");
  c10->SetLogy();
  c10->Print("plots_eff_260624/theta_bVc_beforeafterTag_log.pdf");
  c10->Print("plots_eff_260624/theta_bVc_beforeafterTag_log.png");
  //
  c11->Print("plots_eff_260624/theta_cVs_beforeafterTag.pdf");
  c11->Print("plots_eff_260624/theta_cVs_beforeafterTag.png");
  c11->SetLogy();
  c11->Print("plots_eff_260624/theta_cVs_beforeafterTag_log.pdf");
  c11->Print("plots_eff_260624/theta_cVs_beforeafterTag_log.png");
  //
  c_bVc->Print("plots_eff_260624/bVc_roc.pdf");
  c_bVc->Print("plots_eff_260624/bVc_roc.png");
  c_bVc->SetLogy();
  c_bVc->Print("plots_eff_260624/bVc_roc_log.pdf");
  c_bVc->Print("plots_eff_260624/bVc_roc_log.png");
  //
  c_cVs->Print("plots_eff_260624/cVs_roc.pdf");
  c_cVs->Print("plots_eff_260624/cVs_roc.png");
  c_cVs->SetLogy();
  c_cVs->Print("plots_eff_260624/cVs_roc_log.pdf");
  c_cVs->Print("plots_eff_260624/cVs_roc_log.png");
  //
  c_sVud->Print("plots_eff_260624/sVud_roc.pdf");
  c_sVud->Print("plots_eff_260624/sVud_roc.png");
  c_sVud->SetLogy();
  c_sVud->Print("plots_eff_260624/sVud_roc_log.pdf");
  c_sVud->Print("plots_eff_260624/sVud_roc_log.png");
  //
  c_bVc_eff_p->Print("plots_eff_260624/bVc_eff_p.pdf");
  c_bVc_eff_p->Print("plots_eff_260624/bVc_eff_p.png");
  c_bVc_eff_p->SetLogy();
  c_bVc_eff_p->Print("plots_eff_260624/bVc_eff_p_log.pdf");
  c_bVc_eff_p->Print("plots_eff_260624/bVc_eff_p_log.png");
  //
  c_cVs_eff_p->Print("plots_eff_260624/cVs_eff_p.pdf");
  c_cVs_eff_p->Print("plots_eff_260624/cVs_eff_p.png");
  c_cVs_eff_p->SetLogy();
  c_cVs_eff_p->Print("plots_eff_260624/cVs_eff_p_log.pdf");
  c_cVs_eff_p->Print("plots_eff_260624/cVs_eff_p_log.png");
  //
  c_sVud_eff_p->Print("plots_eff_260624/sVud_eff_p.pdf");
  c_sVud_eff_p->Print("plots_eff_260624/sVud_eff_p.png");
  c_sVud_eff_p->SetLogy();
  c_sVud_eff_p->Print("plots_eff_260624/sVud_eff_p_log.pdf");
  c_sVud_eff_p->Print("plots_eff_260624/sVud_eff_p_log.png");
  //
  c_bVc_eff_theta->Print("plots_eff_260624/bVc_eff_theta.pdf");
  c_bVc_eff_theta->Print("plots_eff_260624/bVc_eff_theta.png");
  c_bVc_eff_theta->SetLogy();
  c_bVc_eff_theta->Print("plots_eff_260624/bVc_eff_theta_log.pdf");
  c_bVc_eff_theta->Print("plots_eff_260624/bVc_eff_theta_log.png");
  //
  c_cVs_eff_theta->Print("plots_eff_260624/cVs_eff_theta.pdf");
  c_cVs_eff_theta->Print("plots_eff_260624/cVs_eff_theta.png");
  c_cVs_eff_theta->SetLogy();
  c_cVs_eff_theta->Print("plots_eff_260624/cVs_eff_theta_log.pdf");
  c_cVs_eff_theta->Print("plots_eff_260624/cVs_eff_theta_log.png");
  //
  c_sVud_eff_theta->Print("plots_eff_260624/sVud_eff_theta.pdf");
  c_sVud_eff_theta->Print("plots_eff_260624/sVud_eff_theta.png");
  c_sVud_eff_theta->SetLogy();
  c_sVud_eff_theta->Print("plots_eff_260624/sVud_eff_theta_log.pdf");
  c_sVud_eff_theta->Print("plots_eff_260624/sVud_eff_theta_log.png");

  // close files after extracting histograms
  h_eff->Close();
  
  cout<<"files closed"<<endl;
  cout<<"DONE"<<endl;
  return -1;
}
