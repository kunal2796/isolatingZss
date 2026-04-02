// z-peak plots before and after tagging
// get significance for each working point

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
#include <TH1F.h>
//#include <TH2I.h>
#include <TGraph.h>
#include <TMath.h>
#include <TLorentzVector.h>
#include <TSystem.h>
//#include <TInterpreter.h>
#include <TTimeStamp.h>

#include <TCanvas.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMarker.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <THStack.h>
#include <TStyle.h>
#include <TColor.h>

using namespace std;

float get_significance(float n_sig, float n_bkg)
{
  float Z = 0;
  Z = TMath::Sqrt(2*((n_sig+n_bkg)*TMath::Log(1+n_sig/n_bkg) - n_sig));
  return Z;
}

int main()
{
  TFile* h_WP1 = new TFile("hists_zpeak_WP1.root", "READ");
  TFile* h_WP2 = new TFile("hists_zpeak_WP2.root", "READ");
  TFile* h_WP3 = new TFile("hists_zpeak_WP3.root", "READ");
  TFile* h_WP4 = new TFile("hists_zpeak_WP4.root", "READ");

  // Read Histograms
  TH1F* plt_zmass_b = (TH1F*)h_WP1->Get("h_zmass_b");
  TH1F* plt_zmass_c = (TH1F*)h_WP1->Get("h_zmass_c");
  TH1F* plt_zmass_u = (TH1F*)h_WP1->Get("h_zmass_u");
  TH1F* plt_zmass_d = (TH1F*)h_WP1->Get("h_zmass_d");
  TH1F* plt_zmass_s = (TH1F*)h_WP1->Get("h_zmass_s");
  //
  TH1F* plt_zmass_b_afterc2 = (TH1F*)h_WP1->Get("h_zmass_b_afterc2");
  TH1F* plt_zmass_c_afterc2 = (TH1F*)h_WP1->Get("h_zmass_c_afterc2");
  TH1F* plt_zmass_u_afterc2 = (TH1F*)h_WP1->Get("h_zmass_u_afterc2");
  TH1F* plt_zmass_d_afterc2 = (TH1F*)h_WP1->Get("h_zmass_d_afterc2");
  TH1F* plt_zmass_s_afterc2 = (TH1F*)h_WP1->Get("h_zmass_s_afterc2");
  //
  TH1F* plt1_zmass_b_afterc3 = (TH1F*)h_WP1->Get("h_zmass_b_afterc3");
  TH1F* plt1_zmass_c_afterc3 = (TH1F*)h_WP1->Get("h_zmass_c_afterc3");
  TH1F* plt1_zmass_u_afterc3 = (TH1F*)h_WP1->Get("h_zmass_u_afterc3");
  TH1F* plt1_zmass_d_afterc3 = (TH1F*)h_WP1->Get("h_zmass_d_afterc3");
  TH1F* plt1_zmass_s_afterc3 = (TH1F*)h_WP1->Get("h_zmass_s_afterc3");
  //
  TH1F* plt1_zmass_b_afterc4 = (TH1F*)h_WP1->Get("h_zmass_b_afterc4");
  TH1F* plt1_zmass_c_afterc4 = (TH1F*)h_WP1->Get("h_zmass_c_afterc4");
  TH1F* plt1_zmass_u_afterc4 = (TH1F*)h_WP1->Get("h_zmass_u_afterc4");
  TH1F* plt1_zmass_d_afterc4 = (TH1F*)h_WP1->Get("h_zmass_d_afterc4");
  TH1F* plt1_zmass_s_afterc4 = (TH1F*)h_WP1->Get("h_zmass_s_afterc4");
  //
  // TH1F* plt_zmass_b = (TH1F*)h_WP2->Get("h_zmass_b");
  // TH1F* plt_zmass_c = (TH1F*)h_WP2->Get("h_zmass_c");
  // TH1F* plt_zmass_u = (TH1F*)h_WP2->Get("h_zmass_u");
  // TH1F* plt_zmass_d = (TH1F*)h_WP2->Get("h_zmass_d");
  // TH1F* plt_zmass_s = (TH1F*)h_WP2->Get("h_zmass_s");
  // //
  // TH1F* plt_zmass_b_afterc2 = (TH1F*)h_WP2->Get("h_zmass_b_afterc2");
  // TH1F* plt_zmass_c_afterc2 = (TH1F*)h_WP2->Get("h_zmass_c_afterc2");
  // TH1F* plt_zmass_u_afterc2 = (TH1F*)h_WP2->Get("h_zmass_u_afterc2");
  // TH1F* plt_zmass_d_afterc2 = (TH1F*)h_WP2->Get("h_zmass_d_afterc2");
  // TH1F* plt_zmass_s_afterc2 = (TH1F*)h_WP2->Get("h_zmass_s_afterc2");
  //
  TH1F* plt2_zmass_b_afterc3 = (TH1F*)h_WP2->Get("h_zmass_b_afterc3");
  TH1F* plt2_zmass_c_afterc3 = (TH1F*)h_WP2->Get("h_zmass_c_afterc3");
  TH1F* plt2_zmass_u_afterc3 = (TH1F*)h_WP2->Get("h_zmass_u_afterc3");
  TH1F* plt2_zmass_d_afterc3 = (TH1F*)h_WP2->Get("h_zmass_d_afterc3");
  TH1F* plt2_zmass_s_afterc3 = (TH1F*)h_WP2->Get("h_zmass_s_afterc3");
  //
  TH1F* plt2_zmass_b_afterc4 = (TH1F*)h_WP2->Get("h_zmass_b_afterc4");
  TH1F* plt2_zmass_c_afterc4 = (TH1F*)h_WP2->Get("h_zmass_c_afterc4");
  TH1F* plt2_zmass_u_afterc4 = (TH1F*)h_WP2->Get("h_zmass_u_afterc4");
  TH1F* plt2_zmass_d_afterc4 = (TH1F*)h_WP2->Get("h_zmass_d_afterc4");
  TH1F* plt2_zmass_s_afterc4 = (TH1F*)h_WP2->Get("h_zmass_s_afterc4");
  //
  // TH1F* plt_zmass_b = (TH1F*)h_WP3->Get("h_zmass_b");
  // TH1F* plt_zmass_c = (TH1F*)h_WP3->Get("h_zmass_c");
  // TH1F* plt_zmass_u = (TH1F*)h_WP3->Get("h_zmass_u");
  // TH1F* plt_zmass_d = (TH1F*)h_WP3->Get("h_zmass_d");
  // TH1F* plt_zmass_s = (TH1F*)h_WP3->Get("h_zmass_s");
  // //
  // TH1F* plt_zmass_b_afterc2 = (TH1F*)h_WP3->Get("h_zmass_b_afterc2");
  // TH1F* plt_zmass_c_afterc2 = (TH1F*)h_WP3->Get("h_zmass_c_afterc2");
  // TH1F* plt_zmass_u_afterc2 = (TH1F*)h_WP3->Get("h_zmass_u_afterc2");
  // TH1F* plt_zmass_d_afterc2 = (TH1F*)h_WP3->Get("h_zmass_d_afterc2");
  // TH1F* plt_zmass_s_afterc2 = (TH1F*)h_WP3->Get("h_zmass_s_afterc2");
  //
  TH1F* plt3_zmass_b_afterc3 = (TH1F*)h_WP3->Get("h_zmass_b_afterc3");
  TH1F* plt3_zmass_c_afterc3 = (TH1F*)h_WP3->Get("h_zmass_c_afterc3");
  TH1F* plt3_zmass_u_afterc3 = (TH1F*)h_WP3->Get("h_zmass_u_afterc3");
  TH1F* plt3_zmass_d_afterc3 = (TH1F*)h_WP3->Get("h_zmass_d_afterc3");
  TH1F* plt3_zmass_s_afterc3 = (TH1F*)h_WP3->Get("h_zmass_s_afterc3");
  //
  TH1F* plt3_zmass_b_afterc4 = (TH1F*)h_WP3->Get("h_zmass_b_afterc4");
  TH1F* plt3_zmass_c_afterc4 = (TH1F*)h_WP3->Get("h_zmass_c_afterc4");
  TH1F* plt3_zmass_u_afterc4 = (TH1F*)h_WP3->Get("h_zmass_u_afterc4");
  TH1F* plt3_zmass_d_afterc4 = (TH1F*)h_WP3->Get("h_zmass_d_afterc4");
  TH1F* plt3_zmass_s_afterc4 = (TH1F*)h_WP3->Get("h_zmass_s_afterc4");
  //
  // TH1F* plt_zmass_b = (TH1F*)h_WP4->Get("h_zmass_b");
  // TH1F* plt_zmass_c = (TH1F*)h_WP4->Get("h_zmass_c");
  // TH1F* plt_zmass_u = (TH1F*)h_WP4->Get("h_zmass_u");
  // TH1F* plt_zmass_d = (TH1F*)h_WP4->Get("h_zmass_d");
  // TH1F* plt_zmass_s = (TH1F*)h_WP4->Get("h_zmass_s");
  // //
  // TH1F* plt_zmass_b_afterc2 = (TH1F*)h_WP4->Get("h_zmass_b_afterc2");
  // TH1F* plt_zmass_c_afterc2 = (TH1F*)h_WP4->Get("h_zmass_c_afterc2");
  // TH1F* plt_zmass_u_afterc2 = (TH1F*)h_WP4->Get("h_zmass_u_afterc2");
  // TH1F* plt_zmass_d_afterc2 = (TH1F*)h_WP4->Get("h_zmass_d_afterc2");
  // TH1F* plt_zmass_s_afterc2 = (TH1F*)h_WP4->Get("h_zmass_s_afterc2");
  //
  TH1F* plt4_zmass_b_afterc3 = (TH1F*)h_WP4->Get("h_zmass_b_afterc3");
  TH1F* plt4_zmass_c_afterc3 = (TH1F*)h_WP4->Get("h_zmass_c_afterc3");
  TH1F* plt4_zmass_u_afterc3 = (TH1F*)h_WP4->Get("h_zmass_u_afterc3");
  TH1F* plt4_zmass_d_afterc3 = (TH1F*)h_WP4->Get("h_zmass_d_afterc3");
  TH1F* plt4_zmass_s_afterc3 = (TH1F*)h_WP4->Get("h_zmass_s_afterc3");
  //
  TH1F* plt4_zmass_b_afterc4 = (TH1F*)h_WP4->Get("h_zmass_b_afterc4");
  TH1F* plt4_zmass_c_afterc4 = (TH1F*)h_WP4->Get("h_zmass_c_afterc4");
  TH1F* plt4_zmass_u_afterc4 = (TH1F*)h_WP4->Get("h_zmass_u_afterc4");
  TH1F* plt4_zmass_d_afterc4 = (TH1F*)h_WP4->Get("h_zmass_d_afterc4");
  TH1F* plt4_zmass_s_afterc4 = (TH1F*)h_WP4->Get("h_zmass_s_afterc4");
  //

  // float chosen_lumi = 100000; // fb-1 (approximating 6e12 Z events)
  float chosen_lumi = 125000; // fb-1 (approximating 6e12 Z events)
  int lumi_legend = chosen_lumi/1000; // For legends and directory names
  // DISAGREEMENT BETWEEN MY CALCULATIONS AND NUMBER QUOTED IN FCC TABLE
  // float scale_factor = 150000/lum; // CAUTION: instead of using a common factor, scale every flavour properly
  // cout<<endl<<"Scaling by a factor of "<<scale_factor<<" to get the luminosity of "<<chosen_lumi<<" fb^-1"<<endl;
  //string luminosity = "#int L = "+to_string(chosen_lumi)+" fb^{-1}";
  // string luminosity = "L = 100 ab^{-1}";
  string luminosity = "L = 125 ab^{-1}";

  // Scaling to the chosen luminosity
  float scale_factor = chosen_lumi/100000;
  cout<<"scaling histograms..."<<endl;
  plt_zmass_b->Scale(scale_factor);
  plt_zmass_c->Scale(scale_factor);
  plt_zmass_u->Scale(scale_factor);
  plt_zmass_d->Scale(scale_factor);
  plt_zmass_s->Scale(scale_factor);
  //
  plt_zmass_b_afterc2->Scale(scale_factor);
  plt_zmass_c_afterc2->Scale(scale_factor);
  plt_zmass_u_afterc2->Scale(scale_factor);
  plt_zmass_d_afterc2->Scale(scale_factor);
  plt_zmass_s_afterc2->Scale(scale_factor);
  //
  plt1_zmass_b_afterc3->Scale(scale_factor);
  plt1_zmass_c_afterc3->Scale(scale_factor);
  plt1_zmass_u_afterc3->Scale(scale_factor);
  plt1_zmass_d_afterc3->Scale(scale_factor);
  plt1_zmass_s_afterc3->Scale(scale_factor);
  //
  plt1_zmass_b_afterc4->Scale(scale_factor);
  plt1_zmass_c_afterc4->Scale(scale_factor);
  plt1_zmass_u_afterc4->Scale(scale_factor);
  plt1_zmass_d_afterc4->Scale(scale_factor);
  plt1_zmass_s_afterc4->Scale(scale_factor);
  //
  plt2_zmass_b_afterc3->Scale(scale_factor);
  plt2_zmass_c_afterc3->Scale(scale_factor);
  plt2_zmass_u_afterc3->Scale(scale_factor);
  plt2_zmass_d_afterc3->Scale(scale_factor);
  plt2_zmass_s_afterc3->Scale(scale_factor);
  //
  plt2_zmass_b_afterc4->Scale(scale_factor);
  plt2_zmass_c_afterc4->Scale(scale_factor);
  plt2_zmass_u_afterc4->Scale(scale_factor);
  plt2_zmass_d_afterc4->Scale(scale_factor);
  plt2_zmass_s_afterc4->Scale(scale_factor);
  //
  plt3_zmass_b_afterc3->Scale(scale_factor);
  plt3_zmass_c_afterc3->Scale(scale_factor);
  plt3_zmass_u_afterc3->Scale(scale_factor);
  plt3_zmass_d_afterc3->Scale(scale_factor);
  plt3_zmass_s_afterc3->Scale(scale_factor);
  //
  plt3_zmass_b_afterc4->Scale(scale_factor);
  plt3_zmass_c_afterc4->Scale(scale_factor);
  plt3_zmass_u_afterc4->Scale(scale_factor);
  plt3_zmass_d_afterc4->Scale(scale_factor);
  plt3_zmass_s_afterc4->Scale(scale_factor);
  //
  plt4_zmass_b_afterc3->Scale(scale_factor);
  plt4_zmass_c_afterc3->Scale(scale_factor);
  plt4_zmass_u_afterc3->Scale(scale_factor);
  plt4_zmass_d_afterc3->Scale(scale_factor);
  plt4_zmass_s_afterc3->Scale(scale_factor);
  //
  plt4_zmass_b_afterc4->Scale(scale_factor);
  plt4_zmass_c_afterc4->Scale(scale_factor);
  plt4_zmass_u_afterc4->Scale(scale_factor);
  plt4_zmass_d_afterc4->Scale(scale_factor);
  plt4_zmass_s_afterc4->Scale(scale_factor);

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
  int WP = 1;
  string s_bc_cut = "0.148";
  string s_ud_cut = "0.582";
  string s_bc_legend = "s/(s+b+c) > "+s_bc_cut;
  string s_ud_legend = "s/(s+u+d) > "+s_ud_cut;
   
  // //  
  // TCanvas *c2 = new TCanvas("c2","FCC-ee Delphes Simulation",700,700);
  // c2->SetLeftMargin(0.15);
  // c2->SetRightMargin(0.05);
  // c2->SetTopMargin(0.09);
  // c2->SetBottomMargin(0.11);
  // //
  // plt_zmass_s->GetXaxis()->SetTitle("m_{jj} [GeV]");
  // plt_zmass_s->GetXaxis()->SetTitleSize(0.045);
  // //plt_zmass_s->GetYaxis()->SetTitle("Events/0.7GeV");
  // plt_zmass_s->Draw("hist");

  // TCanvas *c3 = new TCanvas("c3","FCC-ee Delphes Simulation",700,700);
  // c3->SetLeftMargin(0.15);
  // c3->SetRightMargin(0.05);
  // c3->SetTopMargin(0.09);
  // c3->SetBottomMargin(0.11);
  // //
  // plt_zmass_b->GetXaxis()->SetTitle("m_{jj} [GeV]");
  // plt_zmass_b->GetXaxis()->SetTitleSize(0.045);
  // //plt_zmass_b->GetYaxis()->SetTitle("Events/0.7GeV");
  // plt_zmass_b->Draw("hist");

  // TCanvas *c1 = new TCanvas("c1","FCC-ee Delphes Simulation",700,700);
  // c1->SetLeftMargin(0.15);
  // c1->SetRightMargin(0.05);
  // c1->SetTopMargin(0.09);
  // c1->SetBottomMargin(0.11);
  // //
  // plt_zmass_d->GetXaxis()->SetTitle("m_{jj} [GeV]");
  // plt_zmass_d->GetXaxis()->SetTitleSize(0.045);
  // //plt_zmass_d->GetYaxis()->SetTitle("Events/0.7GeV");
  // plt_zmass_d->Draw("hist");
  
  // TCanvas *c4 = new TCanvas("c4","FCC-ee Delphes Simulation",700,700);
  // c4->SetLeftMargin(0.15);
  // c4->SetRightMargin(0.05);
  // c4->SetTopMargin(0.09);
  // c4->SetBottomMargin(0.11);
  // //
  // plt_zmass_s->SetFillColor(s_color);
  // plt_zmass_b->SetFillColor(b_color);
  // plt_zmass_c->SetFillColor(c_color);
  // plt_zmass_u->SetFillColor(u_color);
  // plt_zmass_d->SetFillColor(d_color);
  // //
  // THStack *hs4 = new THStack("hs4","");
  // //gStyle->SetPalette(kOcean);
  // hs4->Add(plt_zmass_b);
  // hs4->Add(plt_zmass_c);
  // hs4->Add(plt_zmass_u);
  // hs4->Add(plt_zmass_d);
  // hs4->Add(plt_zmass_s);
  // //hs4->Draw("pfc");
  // hs4->Draw("hist");
  // hs4->GetXaxis()->SetTitle("m_{jj} [GeV]");
  // hs4->GetXaxis()->SetTitleSize(0.045);
  // hs4->GetYaxis()->SetTitle("Yield (Events)");
  // //hs4->GetYaxis()->SetRangeUser(0., 530000.);
  // // hs4->SetMinimum(5e5);
  // // hs4->SetMaximum(4e12);
  // hs4->Draw("hist");
  // //  hs4->Draw("pfc");
  // // TPaveLabel *t = new TPaveLabel(0.0, 0.9, 0.3, 1.0, "FCC-ee Simulation (Delphes)", "");
  // // t->Draw();
  // //hs4->GetYaxis()->SetRange(0,80);
  // //c1->SetLogy();
  // //
  // TLatex* text4 = new TLatex();
  // text4->SetNDC();
  // text4->SetTextAlign(12);
  // text4->SetTextFont(42);
  // text4->SetTextSize(0.029);
  // text4->DrawLatex(0.19, 0.9, "#bf{FCC-ee Simulation (Delphes)}");
  // text4->DrawLatex(0.19, 0.86, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  // text4->DrawLatex(0.19, 0.82, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  // text4->DrawLatex(0.19, 0.78, luminosity.c_str());
  // //
  // auto legend4 = new TLegend(0.8,0.68,0.93,0.89);
  // legend4->AddEntry(plt_zmass_s,"Z #rightarrow s#bar{s}","f C");
  // legend4->AddEntry(plt_zmass_d,"Z #rightarrow d#bar{d}","f C");
  // legend4->AddEntry(plt_zmass_u,"Z #rightarrow u#bar{u}","f C");
  // legend4->AddEntry(plt_zmass_c,"Z #rightarrow c#bar{c}","f C");
  // legend4->AddEntry(plt_zmass_b,"Z #rightarrow b#bar{b}","f C");
  // legend4->SetBorderSize(0);
  // legend4->SetTextAlign(22);
  // legend4->SetTextSize(0.029);
  // legend4->Draw();
  // //

  TCanvas *c5 = new TCanvas("c5","FCC-ee Delphes Simulation",700,700);
  c5->SetLeftMargin(0.15);
  c5->SetRightMargin(0.05);
  c5->SetTopMargin(0.09);
  c5->SetBottomMargin(0.11);
  //
  plt_zmass_s_afterc2->SetFillColor(s_color);
  plt_zmass_b_afterc2->SetFillColor(b_color);
  plt_zmass_c_afterc2->SetFillColor(c_color);
  plt_zmass_u_afterc2->SetFillColor(u_color);
  plt_zmass_d_afterc2->SetFillColor(d_color);
  //
  THStack *hs5 = new THStack("hs5","");
  //gStyle->SetPalette(kOcean);
  hs5->Add(plt_zmass_b_afterc2);
  hs5->Add(plt_zmass_c_afterc2);
  hs5->Add(plt_zmass_u_afterc2);
  hs5->Add(plt_zmass_d_afterc2);
  hs5->Add(plt_zmass_s_afterc2);
  //hs5->Draw("pfc");
  hs5->Draw("hist");
  hs5->GetXaxis()->SetTitle("m_{jj} [GeV]");
  hs5->GetXaxis()->SetTitleSize(0.045);
  hs5->GetYaxis()->SetTitle("Yield (Events)");
  //hs5->GetYaxis()->SetRangeUser(0., 530000.);
  // hs5->SetMinimum(5e5);
  // hs5->SetMaximum(4e12);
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
  legend5->AddEntry(plt_zmass_s_afterc2,"Z #rightarrow s#bar{s}","f C");
  legend5->AddEntry(plt_zmass_d_afterc2,"Z #rightarrow d#bar{d}","f C");
  legend5->AddEntry(plt_zmass_u_afterc2,"Z #rightarrow u#bar{u}","f C");
  legend5->AddEntry(plt_zmass_c_afterc2,"Z #rightarrow c#bar{c}","f C");
  legend5->AddEntry(plt_zmass_b_afterc2,"Z #rightarrow b#bar{b}","f C");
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
  plt1_zmass_s_afterc3->SetFillColor(s_color);
  plt1_zmass_b_afterc3->SetFillColor(b_color);
  plt1_zmass_c_afterc3->SetFillColor(c_color);
  plt1_zmass_u_afterc3->SetFillColor(u_color);
  plt1_zmass_d_afterc3->SetFillColor(d_color);
  //
  THStack *hs6 = new THStack("hs6","");
  //gStyle->SetPalette(kOcean);
  hs6->Add(plt1_zmass_b_afterc3);
  hs6->Add(plt1_zmass_c_afterc3);
  hs6->Add(plt1_zmass_u_afterc3);
  hs6->Add(plt1_zmass_d_afterc3);
  hs6->Add(plt1_zmass_s_afterc3);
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
  //text6->DrawLatex(0.19, 0.7, s_bc_legend.c_str());
  text6->DrawLatex(0.19, 0.7, "#bf{WP}: ");
  text6->DrawLatex(0.25, 0.7, "#it{s} vs #it{bc} (10% mistag)");
  text6->DrawLatex(0.25, 0.66, "#it{s} vs #it{ud} (10% mistag)");
  //
  auto legend6 = new TLegend(0.8,0.68,0.93,0.89);
  legend6->AddEntry(plt1_zmass_s_afterc3,"Z #rightarrow s#bar{s}","f C");
  legend6->AddEntry(plt1_zmass_d_afterc3,"Z #rightarrow d#bar{d}","f C");
  legend6->AddEntry(plt1_zmass_u_afterc3,"Z #rightarrow u#bar{u}","f C");
  legend6->AddEntry(plt1_zmass_c_afterc3,"Z #rightarrow c#bar{c}","f C");
  legend6->AddEntry(plt1_zmass_b_afterc3,"Z #rightarrow b#bar{b}","f C");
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
  plt1_zmass_s_afterc4->SetFillColor(s_color);
  plt1_zmass_b_afterc4->SetFillColor(b_color);
  plt1_zmass_c_afterc4->SetFillColor(c_color);
  plt1_zmass_u_afterc4->SetFillColor(u_color);
  plt1_zmass_d_afterc4->SetFillColor(d_color);
  //
  THStack *hs7 = new THStack("hs7","");
  //gStyle->SetPalette(kOcean);
  hs7->Add(plt1_zmass_b_afterc4);
  hs7->Add(plt1_zmass_c_afterc4);
  hs7->Add(plt1_zmass_u_afterc4);
  hs7->Add(plt1_zmass_d_afterc4);
  hs7->Add(plt1_zmass_s_afterc4);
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
  // text7->DrawLatex(0.19, 0.70, s_bc_legend.c_str());
  // text7->DrawLatex(0.19, 0.66, s_ud_legend.c_str());
  text7->DrawLatex(0.19, 0.7, "#bf{WP}: ");
  text7->DrawLatex(0.25, 0.7, "#it{s} vs #it{bc} (10% mistag)");
  text7->DrawLatex(0.25, 0.66, "#it{s} vs #it{ud} (10% mistag)");
  //
  auto legend7 = new TLegend(0.8,0.68,0.93,0.89);
  legend7->AddEntry(plt1_zmass_s_afterc4,"Z #rightarrow s#bar{s}","f C");
  legend7->AddEntry(plt1_zmass_d_afterc4,"Z #rightarrow d#bar{d}","f C");
  legend7->AddEntry(plt1_zmass_u_afterc4,"Z #rightarrow u#bar{u}","f C");
  legend7->AddEntry(plt1_zmass_c_afterc4,"Z #rightarrow c#bar{c}","f C");
  legend7->AddEntry(plt1_zmass_b_afterc4,"Z #rightarrow b#bar{b}","f C");
  legend7->SetBorderSize(0);
  legend7->SetTextAlign(22);
  legend7->SetTextSize(0.029);
  legend7->Draw();
  //

  // cout<<"saving histograms: WP"<<WP<<endl;
  // //
  TTimeStamp now;
  int date = now.GetDate();
  int time = now.GetTime();
  string samay = to_string(time);
  if(samay.length()<6)
    {
      samay = "0"+samay;
    }
  string directoryPath = "./plots_zpeak_"+to_string(lumi_legend)+"ab_"+to_string(date)+"_"+samay+"/";
  gSystem->mkdir(directoryPath.c_str(), true); // create directory if doesn't exist already
  //
  // // c2->Print((directoryPath+"z_ss_beforetag.pdf").c_str());
  // // c2->Print((directoryPath+"z_ss_beforetag.png").c_str());
  // // //
  // // c3->Print((directoryPath+"z_bb_beforetag.pdf").c_str());
  // // c3->Print((directoryPath+"z_bb_beforetag.png").c_str());
  // // //
  // // c1->Print((directoryPath+"z_dd_beforetag.pdf").c_str());
  // // c1->Print((directoryPath+"z_dd_beforetag.png").c_str());
  // // //
  // // c4->Print((directoryPath+"z_peak_beforetag.pdf").c_str());
  // // c4->Print((directoryPath+"z_peak_beforetag.png").c_str());
  // //
  c5->Print((directoryPath+"z_peak_beforetag_afterc2.pdf").c_str());
  c5->Print((directoryPath+"z_peak_beforetag_afterc2.png").c_str());
  // //
  string plotname6_pdf = directoryPath+"z_peak_afterc3_WP"+to_string(WP)+".pdf";
  string plotname6_png = directoryPath+"z_peak_afterc3_WP"+to_string(WP)+".png";
  c6->Print(plotname6_pdf.c_str());
  c6->Print(plotname6_png.c_str());
  //
  string plotname7_pdf = directoryPath+"z_peak_afterc4_WP"+to_string(WP)+".pdf";
  string plotname7_png = directoryPath+"z_peak_afterc4_WP"+to_string(WP)+".png";
  c7->Print(plotname7_pdf.c_str());
  c7->Print(plotname7_png.c_str());

  // /////////////////////////////////

  WP = 2;
  s_bc_cut = "0.928";
  s_ud_cut = "0.678";
  s_bc_legend = "s/(s+b+c) > "+s_bc_cut;
  s_ud_legend = "s/(s+u+d) > "+s_ud_cut;
  //  
  TCanvas *c26 = new TCanvas("c26","FCC-ee Delphes Simulation",700,700);
  c26->SetLeftMargin(0.15);
  c26->SetRightMargin(0.05);
  c26->SetTopMargin(0.09);
  c26->SetBottomMargin(0.11);
  //
  plt2_zmass_s_afterc3->SetFillColor(s_color);
  plt2_zmass_b_afterc3->SetFillColor(b_color);
  plt2_zmass_c_afterc3->SetFillColor(c_color);
  plt2_zmass_u_afterc3->SetFillColor(u_color);
  plt2_zmass_d_afterc3->SetFillColor(d_color);
  //
  THStack *hs26 = new THStack("hs26","");
  //gStyle->SetPalette(kOcean);
  hs26->Add(plt2_zmass_b_afterc3);
  hs26->Add(plt2_zmass_c_afterc3);
  hs26->Add(plt2_zmass_u_afterc3);
  hs26->Add(plt2_zmass_d_afterc3);
  hs26->Add(plt2_zmass_s_afterc3);
  //hs26->Draw("pfc");
  hs26->Draw("hist");
  hs26->GetXaxis()->SetTitle("m_{jj} [GeV]");
  hs26->GetXaxis()->SetTitleSize(0.045);
  hs26->GetYaxis()->SetTitle("Yield (Events)");
  hs26->GetYaxis()->SetRangeUser(0., 530000.);
  hs26->Draw("hist");
  //  hs26->Draw("pfc");
  // TPaveLabel *t = new TPaveLabel(0.0, 0.9, 0.3, 1.0, "FCC-ee Simulation (Delphes)", "");
  // t->Draw();
  //hs26->GetYaxis()->SetRange(0,80);
  //c1->SetLogy();
  //
  TLatex* text26 = new TLatex();
  text26->SetNDC();
  text26->SetTextAlign(12);
  text26->SetTextFont(42);
  text26->SetTextSize(0.029);
  text26->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text26->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text26->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text26->DrawLatex(0.19, 0.78, luminosity.c_str());
  text26->DrawLatex(0.19, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  // text26->DrawLatex(0.19, 0.7, s_bc_legend.c_str());
  text26->DrawLatex(0.19, 0.7, "#bf{WP}: ");
  text26->DrawLatex(0.25, 0.7, "#it{s} vs #it{bc} (1% mistag)");
  //
  auto legend26 = new TLegend(0.8,0.68,0.93,0.89);
  legend26->AddEntry(plt2_zmass_s_afterc3,"Z #rightarrow s#bar{s}","f C");
  legend26->AddEntry(plt2_zmass_d_afterc3,"Z #rightarrow d#bar{d}","f C");
  legend26->AddEntry(plt2_zmass_u_afterc3,"Z #rightarrow u#bar{u}","f C");
  legend26->AddEntry(plt2_zmass_c_afterc3,"Z #rightarrow c#bar{c}","f C");
  legend26->AddEntry(plt2_zmass_b_afterc3,"Z #rightarrow b#bar{b}","f C");
  legend26->SetBorderSize(0);
  legend26->SetTextAlign(22);
  legend26->SetTextSize(0.029);
  legend26->Draw();
  //

  TCanvas *c27 = new TCanvas("c27","FCC-ee Delphes Simulation",700,700);
  c27->SetLeftMargin(0.15);
  c27->SetRightMargin(0.05);
  c27->SetTopMargin(0.09);
  c27->SetBottomMargin(0.11);
  //
  plt2_zmass_s_afterc4->SetFillColor(s_color);
  plt2_zmass_b_afterc4->SetFillColor(b_color);
  plt2_zmass_c_afterc4->SetFillColor(c_color);
  plt2_zmass_u_afterc4->SetFillColor(u_color);
  plt2_zmass_d_afterc4->SetFillColor(d_color);
  //
  THStack *hs27 = new THStack("hs27","");
  //gStyle->SetPalette(kOcean);
  hs27->Add(plt2_zmass_b_afterc4);
  hs27->Add(plt2_zmass_c_afterc4);
  hs27->Add(plt2_zmass_u_afterc4);
  hs27->Add(plt2_zmass_d_afterc4);
  hs27->Add(plt2_zmass_s_afterc4);
  //hs27->Draw("pfc");
  hs27->Draw("hist");
  hs27->GetXaxis()->SetTitle("m_{jj} [GeV]");
  hs27->GetXaxis()->SetTitleSize(0.045);
  hs27->GetYaxis()->SetTitle("Yield (Events)");
  hs27->GetYaxis()->SetRangeUser(0., 530000.);
  hs27->Draw("hist");
  //  hs27->Draw("pfc");
  // TPaveLabel *t = new TPaveLabel(0.0, 0.9, 0.3, 1.0, "FCC-ee Simulation (Delphes)", "");
  // t->Draw();
  //hs27->GetYaxis()->SetRange(0,80);
  //c1->SetLogy();
  //
  TLatex* text27 = new TLatex();
  text27->SetNDC();
  text27->SetTextAlign(12);
  text27->SetTextFont(42);
  text27->SetTextSize(0.029);
  text27->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text27->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text27->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text27->DrawLatex(0.19, 0.78, luminosity.c_str());
  text27->DrawLatex(0.19, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  // text27->DrawLatex(0.19, 0.70, s_bc_legend.c_str());
  // text27->DrawLatex(0.19, 0.66, s_ud_legend.c_str());
  text27->DrawLatex(0.19, 0.7, "#bf{WP}: ");
  text27->DrawLatex(0.25, 0.7, "#it{s} vs #it{bc} (1% mistag)");
  text27->DrawLatex(0.25, 0.66, "#it{s} vs #it{ud} (10% mistag)");
  //
  auto legend27 = new TLegend(0.8,0.68,0.93,0.89);
  legend27->AddEntry(plt2_zmass_s_afterc4,"Z #rightarrow s#bar{s}","f C");
  legend27->AddEntry(plt2_zmass_d_afterc4,"Z #rightarrow d#bar{d}","f C");
  legend27->AddEntry(plt2_zmass_u_afterc4,"Z #rightarrow u#bar{u}","f C");
  legend27->AddEntry(plt2_zmass_c_afterc4,"Z #rightarrow c#bar{c}","f C");
  legend27->AddEntry(plt2_zmass_b_afterc4,"Z #rightarrow b#bar{b}","f C");
  legend27->SetBorderSize(0);
  legend27->SetTextAlign(22);
  legend27->SetTextSize(0.029);
  legend27->Draw();
  //

  cout<<"saving histograms: WP"<<WP<<endl;
  //
  plotname6_pdf = directoryPath+"z_peak_afterc3_WP"+to_string(WP)+".pdf";
  plotname6_png = directoryPath+"z_peak_afterc3_WP"+to_string(WP)+".png";
  c26->Print(plotname6_pdf.c_str());
  c26->Print(plotname6_png.c_str());
  //
  plotname7_pdf = directoryPath+"z_peak_afterc4_WP"+to_string(WP)+".pdf";
  plotname7_png = directoryPath+"z_peak_afterc4_WP"+to_string(WP)+".png";
  c27->Print(plotname7_pdf.c_str());
  c27->Print(plotname7_png.c_str());

  /////////////////////////////////

  WP = 3;
  s_bc_cut = "0.928";
  s_ud_cut = "0.878";
  s_bc_legend = "s/(s+b+c) > "+s_bc_cut;
  s_ud_legend = "s/(s+u+d) > "+s_ud_cut;
  //  
  TCanvas *c36 = new TCanvas("c36","FCC-ee Delphes Simulation",700,700);
  c36->SetLeftMargin(0.15);
  c36->SetRightMargin(0.05);
  c36->SetTopMargin(0.09);
  c36->SetBottomMargin(0.11);
  //
  plt3_zmass_s_afterc3->SetFillColor(s_color);
  plt3_zmass_b_afterc3->SetFillColor(b_color);
  plt3_zmass_c_afterc3->SetFillColor(c_color);
  plt3_zmass_u_afterc3->SetFillColor(u_color);
  plt3_zmass_d_afterc3->SetFillColor(d_color);
  //
  THStack *hs36 = new THStack("hs36","");
  //gStyle->SetPalette(kOcean);
  hs36->Add(plt3_zmass_b_afterc3);
  hs36->Add(plt3_zmass_c_afterc3);
  hs36->Add(plt3_zmass_u_afterc3);
  hs36->Add(plt3_zmass_d_afterc3);
  hs36->Add(plt3_zmass_s_afterc3);
  //hs36->Draw("pfc");
  hs36->Draw("hist");
  hs36->GetXaxis()->SetTitle("m_{jj} [GeV]");
  hs36->GetXaxis()->SetTitleSize(0.045);
  hs36->GetYaxis()->SetTitle("Yield (Events)");
  hs36->GetYaxis()->SetRangeUser(0., 530000.);
  hs36->Draw("hist");
  //  hs36->Draw("pfc");
  // TPaveLabel *t = new TPaveLabel(0.0, 0.9, 0.3, 1.0, "FCC-ee Simulation (Delphes)", "");
  // t->Draw();
  //hs36->GetYaxis()->SetRange(0,80);
  //c1->SetLogy();
  //
  TLatex* text36 = new TLatex();
  text36->SetNDC();
  text36->SetTextAlign(12);
  text36->SetTextFont(42);
  text36->SetTextSize(0.029);
  text36->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text36->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text36->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text36->DrawLatex(0.19, 0.78, luminosity.c_str());
  text36->DrawLatex(0.19, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  // text36->DrawLatex(0.19, 0.7, s_bc_legend.c_str());
  text36->DrawLatex(0.19, 0.7, "#bf{WP}: ");
  text36->DrawLatex(0.25, 0.7, "#it{s} vs #it{bc} (1% mistag)");
  //
  auto legend36 = new TLegend(0.8,0.68,0.93,0.89);
  legend36->AddEntry(plt3_zmass_s_afterc3,"Z #rightarrow s#bar{s}","f C");
  legend36->AddEntry(plt3_zmass_d_afterc3,"Z #rightarrow d#bar{d}","f C");
  legend36->AddEntry(plt3_zmass_u_afterc3,"Z #rightarrow u#bar{u}","f C");
  legend36->AddEntry(plt3_zmass_c_afterc3,"Z #rightarrow c#bar{c}","f C");
  legend36->AddEntry(plt3_zmass_b_afterc3,"Z #rightarrow b#bar{b}","f C");
  legend36->SetBorderSize(0);
  legend36->SetTextAlign(22);
  legend36->SetTextSize(0.029);
  legend36->Draw();
  //

  TCanvas *c37 = new TCanvas("c37","FCC-ee Delphes Simulation",700,700);
  c37->SetLeftMargin(0.15);
  c37->SetRightMargin(0.05);
  c37->SetTopMargin(0.09);
  c37->SetBottomMargin(0.11);
  //
  plt3_zmass_s_afterc4->SetFillColor(s_color);
  plt3_zmass_b_afterc4->SetFillColor(b_color);
  plt3_zmass_c_afterc4->SetFillColor(c_color);
  plt3_zmass_u_afterc4->SetFillColor(u_color);
  plt3_zmass_d_afterc4->SetFillColor(d_color);
  //
  THStack *hs37 = new THStack("hs37","");
  //gStyle->SetPalette(kOcean);
  hs37->Add(plt3_zmass_b_afterc4);
  hs37->Add(plt3_zmass_c_afterc4);
  hs37->Add(plt3_zmass_u_afterc4);
  hs37->Add(plt3_zmass_d_afterc4);
  hs37->Add(plt3_zmass_s_afterc4);
  //hs37->Draw("pfc");
  hs37->Draw("hist");
  hs37->GetXaxis()->SetTitle("m_{jj} [GeV]");
  hs37->GetXaxis()->SetTitleSize(0.045);
  hs37->GetYaxis()->SetTitle("Yield (Events)");
  hs37->GetYaxis()->SetRangeUser(0., 530000.);
  hs37->Draw("hist");
  //  hs37->Draw("pfc");
  // TPaveLabel *t = new TPaveLabel(0.0, 0.9, 0.3, 1.0, "FCC-ee Simulation (Delphes)", "");
  // t->Draw();
  //hs37->GetYaxis()->SetRange(0,80);
  //c1->SetLogy();
  //
  TLatex* text37 = new TLatex();
  text37->SetNDC();
  text37->SetTextAlign(12);
  text37->SetTextFont(42);
  text37->SetTextSize(0.029);
  text37->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text37->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text37->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text37->DrawLatex(0.19, 0.78, luminosity.c_str());
  text37->DrawLatex(0.19, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  // text37->DrawLatex(0.19, 0.70, s_bc_legend.c_str());
  // text37->DrawLatex(0.19, 0.66, s_ud_legend.c_str());
  text37->DrawLatex(0.19, 0.7, "#bf{WP}: ");
  text37->DrawLatex(0.25, 0.7, "#it{s} vs #it{bc} (1% mistag)");
  text37->DrawLatex(0.25, 0.66, "#it{s} vs #it{ud} (1% mistag)");
  //
  auto legend37 = new TLegend(0.8,0.68,0.93,0.89);
  legend37->AddEntry(plt3_zmass_s_afterc4,"Z #rightarrow s#bar{s}","f C");
  legend37->AddEntry(plt3_zmass_d_afterc4,"Z #rightarrow d#bar{d}","f C");
  legend37->AddEntry(plt3_zmass_u_afterc4,"Z #rightarrow u#bar{u}","f C");
  legend37->AddEntry(plt3_zmass_c_afterc4,"Z #rightarrow c#bar{c}","f C");
  legend37->AddEntry(plt3_zmass_b_afterc4,"Z #rightarrow b#bar{b}","f C");
  legend37->SetBorderSize(0);
  legend37->SetTextAlign(22);
  legend37->SetTextSize(0.029);
  legend37->Draw();
  //

  cout<<"saving histograms: WP"<<WP<<endl;
  
  plotname6_pdf = directoryPath+"z_peak_afterc3_WP"+to_string(WP)+".pdf";
  plotname6_png = directoryPath+"z_peak_afterc3_WP"+to_string(WP)+".png";
  c36->Print(plotname6_pdf.c_str());
  c36->Print(plotname6_png.c_str());
  c36->Print("plots_zpeak_125ab_20230928_151948/z_peak_afterc3_WP3.pdf");
  //
  plotname7_pdf = directoryPath+"z_peak_afterc4_WP"+to_string(WP)+".pdf";
  plotname7_png = directoryPath+"z_peak_afterc4_WP"+to_string(WP)+".png";
  c37->Print(plotname7_pdf.c_str());
  c37->Print(plotname7_png.c_str());

  c37->Print("plots_zpeak_125ab_20230928_151948/z_peak_afterc4_WP3.pdf");

  // /////////////////////////////////

  WP = 4;
  s_bc_cut = "0.984";
  s_ud_cut = "0.968";
  s_bc_legend = "s/(s+b+c) > "+s_bc_cut;
  s_ud_legend = "s/(s+u+d) > "+s_ud_cut;
  //  
  TCanvas *c46 = new TCanvas("c46","FCC-ee Delphes Simulation",700,700);
  c46->SetLeftMargin(0.15);
  c46->SetRightMargin(0.05);
  c46->SetTopMargin(0.09);
  c46->SetBottomMargin(0.11);
  //
  plt4_zmass_s_afterc3->SetFillColor(s_color);
  plt4_zmass_b_afterc3->SetFillColor(b_color);
  plt4_zmass_c_afterc3->SetFillColor(c_color);
  plt4_zmass_u_afterc3->SetFillColor(u_color);
  plt4_zmass_d_afterc3->SetFillColor(d_color);
  //
  THStack *hs46 = new THStack("hs46","");
  //gStyle->SetPalette(kOcean);
  hs46->Add(plt4_zmass_b_afterc3);
  hs46->Add(plt4_zmass_c_afterc3);
  hs46->Add(plt4_zmass_u_afterc3);
  hs46->Add(plt4_zmass_d_afterc3);
  hs46->Add(plt4_zmass_s_afterc3);
  //hs46->Draw("pfc");
  hs46->Draw("hist");
  hs46->GetXaxis()->SetTitle("m_{jj} [GeV]");
  hs46->GetXaxis()->SetTitleSize(0.045);
  hs46->GetYaxis()->SetTitle("Yield (Events)");
  hs46->GetYaxis()->SetRangeUser(0., 530000.);
  hs46->Draw("hist");
  //  hs46->Draw("pfc");
  // TPaveLabel *t = new TPaveLabel(0.0, 0.9, 0.3, 1.0, "FCC-ee Simulation (Delphes)", "");
  // t->Draw();
  //hs46->GetYaxis()->SetRange(0,80);
  //c1->SetLogy();
  //
  TLatex* text46 = new TLatex();
  text46->SetNDC();
  text46->SetTextAlign(12);
  text46->SetTextFont(42);
  text46->SetTextSize(0.029);
  text46->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text46->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text46->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text46->DrawLatex(0.19, 0.78, luminosity.c_str());
  text46->DrawLatex(0.19, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  // text46->DrawLatex(0.19, 0.7, s_bc_legend.c_str());
  text46->DrawLatex(0.19, 0.7, "#bf{WP}: ");
  text46->DrawLatex(0.25, 0.7, "#it{s} vs #it{bc} (0.1% mistag)");
  //
  auto legend46 = new TLegend(0.8,0.68,0.93,0.89);
  legend46->AddEntry(plt4_zmass_s_afterc3,"Z #rightarrow s#bar{s}","f C");
  legend46->AddEntry(plt4_zmass_d_afterc3,"Z #rightarrow d#bar{d}","f C");
  legend46->AddEntry(plt4_zmass_u_afterc3,"Z #rightarrow u#bar{u}","f C");
  legend46->AddEntry(plt4_zmass_c_afterc3,"Z #rightarrow c#bar{c}","f C");
  legend46->AddEntry(plt4_zmass_b_afterc3,"Z #rightarrow b#bar{b}","f C");
  legend46->SetBorderSize(0);
  legend46->SetTextAlign(22);
  legend46->SetTextSize(0.029);
  legend46->Draw();
  //

  TCanvas *c47 = new TCanvas("c47","FCC-ee Delphes Simulation",700,700);
  c47->SetLeftMargin(0.15);
  c47->SetRightMargin(0.05);
   c47->SetTopMargin(0.09);
  c47->SetBottomMargin(0.11);
  //
  plt4_zmass_s_afterc4->SetFillColor(s_color);
  plt4_zmass_b_afterc4->SetFillColor(b_color);
  plt4_zmass_c_afterc4->SetFillColor(c_color);
  plt4_zmass_u_afterc4->SetFillColor(u_color);
  plt4_zmass_d_afterc4->SetFillColor(d_color);
  //
  THStack *hs47 = new THStack("hs47","");
  //gStyle->SetPalette(kOcean);
  hs47->Add(plt4_zmass_b_afterc4);
  hs47->Add(plt4_zmass_c_afterc4);
  hs47->Add(plt4_zmass_u_afterc4);
  hs47->Add(plt4_zmass_d_afterc4);
  hs47->Add(plt4_zmass_s_afterc4);
  //hs47->Draw("pfc");
  hs47->Draw("hist");
  hs47->GetXaxis()->SetTitle("m_{jj} [GeV]");
  hs47->GetXaxis()->SetTitleSize(0.045);
  hs47->GetYaxis()->SetTitle("Yield (Events)");
  hs47->GetYaxis()->SetRangeUser(0., 530000.);
  hs47->Draw("hist");
  //  hs47->Draw("pfc");
  // TPaveLabel *t = new TPaveLabel(0.0, 0.9, 0.3, 1.0, "FCC-ee Simulation (Delphes)", "");
  // t->Draw();
  //hs47->GetYaxis()->SetRange(0,80);
  //c1->SetLogy();
  //
  TLatex* text47 = new TLatex();
  text47->SetNDC();
  text47->SetTextAlign(12);
  text47->SetTextFont(42);
  text47->SetTextSize(0.029);
  text47->DrawLatex(0.19, 0.88, "#bf{FCC-ee Simulation (Delphes)}");
  text47->DrawLatex(0.19, 0.84, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text47->DrawLatex(0.19, 0.8, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  text47->DrawLatex(0.19, 0.78, luminosity.c_str());
  text47->DrawLatex(0.19, 0.74, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  // text47->DrawLatex(0.19, 0.70, s_bc_legend.c_str());
  // text47->DrawLatex(0.19, 0.66, s_ud_legend.c_str());
  text47->DrawLatex(0.19, 0.7, "#bf{WP}: ");
  text47->DrawLatex(0.25, 0.7, "#it{s} vs #it{bc} (0.1% mistag)");
  text47->DrawLatex(0.25, 0.66, "#it{s} vs #it{ud} (0.1% mistag)");
  //
  auto legend47 = new TLegend(0.8,0.68,0.93,0.89);
  legend47->AddEntry(plt4_zmass_s_afterc4,"Z #rightarrow s#bar{s}","f C");
  legend47->AddEntry(plt4_zmass_d_afterc4,"Z #rightarrow d#bar{d}","f C");
  legend47->AddEntry(plt4_zmass_u_afterc4,"Z #rightarrow u#bar{u}","f C");
  legend47->AddEntry(plt4_zmass_c_afterc4,"Z #rightarrow c#bar{c}","f C");
  legend47->AddEntry(plt4_zmass_b_afterc4,"Z #rightarrow b#bar{b}","f C");
  legend47->SetBorderSize(0);
  legend47->SetTextAlign(22);
  legend47->SetTextSize(0.029);
  legend47->Draw();
  //

  cout<<"saving histograms: WP"<<WP<<endl;
  //
  plotname6_pdf = directoryPath+"z_peak_afterc3_WP"+to_string(WP)+".pdf";
  plotname6_png = directoryPath+"z_peak_afterc3_WP"+to_string(WP)+".png";
  c46->Print(plotname6_pdf.c_str());
  c46->Print(plotname6_png.c_str());
  //
  plotname7_pdf = directoryPath+"z_peak_afterc4_WP"+to_string(WP)+".pdf";
  plotname7_png = directoryPath+"z_peak_afterc4_WP"+to_string(WP)+".png";
  c47->Print(plotname7_pdf.c_str());
  c47->Print(plotname7_png.c_str());

  /////////////////////////////////////////
  //////// Discovery Significance /////////
  /////////////////////////////////////////

  // choose range for Z peak [GeV]
  float mInv_start = 75;
  float mInv_end   = 105;
  
  float bin_width = 0.7;
  int bin_start = (mInv_start - 40)/bin_width;
  int bin_end   = (mInv_end - 40)/bin_width;

  // cout<<"calculating significance in the bin range ("<<bin_start<<", "<<bin_end<<")"<<endl;

  // WP1
  float N_s1 = plt1_zmass_s_afterc4->Integral(bin_start, bin_end);
  float N_b1 = plt1_zmass_b_afterc4->Integral(bin_start, bin_end) + plt1_zmass_c_afterc4->Integral(bin_start, bin_end) + plt1_zmass_u_afterc4->Integral(bin_start, bin_end) + plt1_zmass_d_afterc4->Integral(bin_start, bin_end);
  //
  float sig_WP1 = get_significance(N_s1, N_b1);
  //
  float N_s1_c3 = plt1_zmass_s_afterc3->Integral(bin_start, bin_end);
  float N_b1_c3 = plt1_zmass_b_afterc3->Integral(bin_start, bin_end) + plt1_zmass_c_afterc3->Integral(bin_start, bin_end) + plt1_zmass_u_afterc3->Integral(bin_start, bin_end) + plt1_zmass_d_afterc3->Integral(bin_start, bin_end);
  //
  float sig_WP1_c3 = get_significance(N_s1_c3, N_b1_c3);

  // WP2
  float N_s2 = plt2_zmass_s_afterc4->Integral(bin_start, bin_end);
  float N_b2 = plt2_zmass_b_afterc4->Integral(bin_start, bin_end) + plt2_zmass_c_afterc4->Integral(bin_start, bin_end) + plt2_zmass_u_afterc4->Integral(bin_start, bin_end) + plt2_zmass_d_afterc4->Integral(bin_start, bin_end);
  //
  float sig_WP2 = get_significance(N_s2, N_b2);
  //
  float N_s2_c3 = plt2_zmass_s_afterc3->Integral(bin_start, bin_end);
  float N_b2_c3 = plt2_zmass_b_afterc3->Integral(bin_start, bin_end) + plt2_zmass_c_afterc3->Integral(bin_start, bin_end) + plt2_zmass_u_afterc3->Integral(bin_start, bin_end) + plt2_zmass_d_afterc3->Integral(bin_start, bin_end);
  //
  float sig_WP2_c3 = get_significance(N_s2_c3, N_b2_c3);

  // WP3
  float N_s3 = plt3_zmass_s_afterc4->Integral(bin_start, bin_end);
  float N_b3 = plt3_zmass_b_afterc4->Integral(bin_start, bin_end) + plt3_zmass_c_afterc4->Integral(bin_start, bin_end) + plt3_zmass_u_afterc4->Integral(bin_start, bin_end) + plt3_zmass_d_afterc4->Integral(bin_start, bin_end);
  //
  float sig_WP3 = get_significance(N_s3, N_b3);
  //
  float N_s3_c3 = plt3_zmass_s_afterc3->Integral(bin_start, bin_end);
  float N_b3_c3 = plt3_zmass_b_afterc3->Integral(bin_start, bin_end) + plt3_zmass_c_afterc3->Integral(bin_start, bin_end) + plt3_zmass_u_afterc3->Integral(bin_start, bin_end) + plt3_zmass_d_afterc3->Integral(bin_start, bin_end);
  //
  float sig_WP3_c3 = get_significance(N_s3_c3, N_b3_c3);

  // WP4
  float N_s4 = plt4_zmass_s_afterc4->Integral(bin_start, bin_end);
  float N_b4 = plt4_zmass_b_afterc4->Integral(bin_start, bin_end) + plt4_zmass_c_afterc4->Integral(bin_start, bin_end) + plt4_zmass_u_afterc4->Integral(bin_start, bin_end) + plt4_zmass_d_afterc4->Integral(bin_start, bin_end);
  //
  float sig_WP4 = get_significance(N_s4, N_b4);
  //
  float N_s4_c3 = plt4_zmass_s_afterc3->Integral(bin_start, bin_end);
  float N_b4_c3 = plt4_zmass_b_afterc3->Integral(bin_start, bin_end) + plt4_zmass_c_afterc3->Integral(bin_start, bin_end) + plt4_zmass_u_afterc3->Integral(bin_start, bin_end) + plt4_zmass_d_afterc3->Integral(bin_start, bin_end);
  //
  float sig_WP4_c3 = get_significance(N_s4_c3, N_b4_c3);

  cout<<"WP \t N_sig \t \t N_bkg \t \t Significance"<<endl;
  cout<<"1 \t "<<N_s1<<" \t "<<N_b1<<" \t "<<sig_WP1<<endl;
  cout<<"2 \t "<<N_s2<<" \t "<<N_b2<<" \t "<<sig_WP2<<endl;
  cout<<"3 \t "<<N_s3<<" \t "<<N_b3<<" \t "<<sig_WP3<<endl;
  cout<<"4 \t "<<N_s4<<" \t "<<N_b4<<" \t "<<sig_WP4<<endl;
  //
  cout<<endl<<"after only s vs bc"<<endl;
  cout<<"WP \t N_sig \t \t N_bkg \t \t Significance"<<endl;
  cout<<"1 \t "<<N_s1_c3<<" \t "<<N_b1_c3<<" \t "<<sig_WP1_c3<<endl;
  cout<<"2 \t "<<N_s2_c3<<" \t "<<N_b2_c3<<" \t "<<sig_WP2_c3<<endl;
  cout<<"3 \t "<<N_s3_c3<<" \t "<<N_b3_c3<<" \t "<<sig_WP3_c3<<endl;
  cout<<"4 \t "<<N_s4_c3<<" \t "<<N_b4_c3<<" \t "<<sig_WP4_c3<<endl;
  cout<<endl;

  // plot significance vs luminosity
  // int plot_entries = 18; // from 1fb-1 to 131.072ab-1 in steps of x2
  // int plot_entries = 18; // from 10 nb-1 to ... in steps of x1.3
  int plot_entries = 24; // from 10/1.3^4 nb-1 to ... in steps of x1.3
  float sig_WP1_loop[plot_entries];
  float sig_WP2_loop[plot_entries];
  float sig_WP3_loop[plot_entries];
  float sig_WP4_loop[plot_entries];
  //
  float sig_WP1_loop_c3[plot_entries];
  float sig_WP2_loop_c3[plot_entries];
  float sig_WP3_loop_c3[plot_entries];
  float sig_WP4_loop_c3[plot_entries];
  //
  float luminosity_loop[plot_entries];
  //
  float old_scaling = scale_factor;

  for(unsigned int i=0; i<plot_entries; i++)
    {
      // luminosity_loop[i] = pow(1.3,i)*10; // for x-axis [nb-1]
      // WHY DID i CHOOSE 1.3? random?
      luminosity_loop[i] = pow(1.3,i)*10/pow(1.3,4); // for x-axis [nb-1] - to start from 10/1.3^4nb-1 instead 10nb-1
      // luminosity_loop[i] = pow(1.3,i)/100; // for x-axis [fb-1]
      // luminosity_loop[i] = ((float)i+1)*5/100; // for x-axis [pb-1]

      // scale hits in loop
      float scaling = (float)luminosity_loop[i]/100000000000; // 100000000000 instead of 100 to convert ab-1 to nb-1
      // float scaling = (float)luminosity_loop[i]/100000000; // 100000000 instead of 100 to convert ab-1 to pb-1
      // float scaling = (float)luminosity_loop[i]/100000; // 100000 instead of 100 to convert ab-1 to fb-1
      // float scaling = (float)luminosity_loop[i]/100; // 100000 instead of 100 to convert ab-1 to fb-1
      cout<<endl<<"Scaling by "<<scaling/old_scaling<<endl;
      plt1_zmass_s_afterc4->Scale(scaling/old_scaling);
      plt1_zmass_b_afterc4->Scale(scaling/old_scaling);
      plt1_zmass_c_afterc4->Scale(scaling/old_scaling);
      plt1_zmass_u_afterc4->Scale(scaling/old_scaling);
      plt1_zmass_d_afterc4->Scale(scaling/old_scaling);
      //
      plt2_zmass_s_afterc4->Scale(scaling/old_scaling);
      plt2_zmass_b_afterc4->Scale(scaling/old_scaling);
      plt2_zmass_c_afterc4->Scale(scaling/old_scaling);
      plt2_zmass_u_afterc4->Scale(scaling/old_scaling);
      plt2_zmass_d_afterc4->Scale(scaling/old_scaling);
      //
      plt3_zmass_s_afterc4->Scale(scaling/old_scaling);
      plt3_zmass_b_afterc4->Scale(scaling/old_scaling);
      plt3_zmass_c_afterc4->Scale(scaling/old_scaling);
      plt3_zmass_u_afterc4->Scale(scaling/old_scaling);
      plt3_zmass_d_afterc4->Scale(scaling/old_scaling);
      //
      plt4_zmass_s_afterc4->Scale(scaling/old_scaling);
      plt4_zmass_b_afterc4->Scale(scaling/old_scaling);
      plt4_zmass_c_afterc4->Scale(scaling/old_scaling);
      plt4_zmass_u_afterc4->Scale(scaling/old_scaling);
      plt4_zmass_d_afterc4->Scale(scaling/old_scaling);
      //
      plt1_zmass_s_afterc3->Scale(scaling/old_scaling);
      plt1_zmass_b_afterc3->Scale(scaling/old_scaling);
      plt1_zmass_c_afterc3->Scale(scaling/old_scaling);
      plt1_zmass_u_afterc3->Scale(scaling/old_scaling);
      plt1_zmass_d_afterc3->Scale(scaling/old_scaling);
      //
      plt2_zmass_s_afterc3->Scale(scaling/old_scaling);
      plt2_zmass_b_afterc3->Scale(scaling/old_scaling);
      plt2_zmass_c_afterc3->Scale(scaling/old_scaling);
      plt2_zmass_u_afterc3->Scale(scaling/old_scaling);
      plt2_zmass_d_afterc3->Scale(scaling/old_scaling);
      //
      plt3_zmass_s_afterc3->Scale(scaling/old_scaling);
      plt3_zmass_b_afterc3->Scale(scaling/old_scaling);
      plt3_zmass_c_afterc3->Scale(scaling/old_scaling);
      plt3_zmass_u_afterc3->Scale(scaling/old_scaling);
      plt3_zmass_d_afterc3->Scale(scaling/old_scaling);
      //
      plt4_zmass_s_afterc3->Scale(scaling/old_scaling);
      plt4_zmass_b_afterc3->Scale(scaling/old_scaling);
      plt4_zmass_c_afterc3->Scale(scaling/old_scaling);
      plt4_zmass_u_afterc3->Scale(scaling/old_scaling);
      plt4_zmass_d_afterc3->Scale(scaling/old_scaling);
      //
      old_scaling = scaling;
      //
      // WP1
      float N_sig1 = plt1_zmass_s_afterc4->Integral(bin_start, bin_end);
      float N_bkg1 = plt1_zmass_b_afterc4->Integral(bin_start, bin_end) + plt1_zmass_c_afterc4->Integral(bin_start, bin_end) + plt1_zmass_u_afterc4->Integral(bin_start, bin_end) + plt1_zmass_d_afterc4->Integral(bin_start, bin_end);
      //
      sig_WP1_loop[i] = get_significance(N_sig1, N_bkg1);
      //
      float N_sig1_c3 = plt1_zmass_s_afterc3->Integral(bin_start, bin_end);
      float N_bkg1_c3 = plt1_zmass_b_afterc3->Integral(bin_start, bin_end) + plt1_zmass_c_afterc3->Integral(bin_start, bin_end) + plt1_zmass_u_afterc3->Integral(bin_start, bin_end) + plt1_zmass_d_afterc3->Integral(bin_start, bin_end);
      //
      sig_WP1_loop_c3[i] = get_significance(N_sig1_c3, N_bkg1_c3);
      
      // WP2
      float N_sig2 = plt2_zmass_s_afterc4->Integral(bin_start, bin_end);
      float N_bkg2 = plt2_zmass_b_afterc4->Integral(bin_start, bin_end) + plt2_zmass_c_afterc4->Integral(bin_start, bin_end) + plt2_zmass_u_afterc4->Integral(bin_start, bin_end) + plt2_zmass_d_afterc4->Integral(bin_start, bin_end);
      //
      sig_WP2_loop[i] = get_significance(N_sig2, N_bkg2);
      //
      float N_sig2_c3 = plt2_zmass_s_afterc3->Integral(bin_start, bin_end);
      float N_bkg2_c3 = plt2_zmass_b_afterc3->Integral(bin_start, bin_end) + plt2_zmass_c_afterc3->Integral(bin_start, bin_end) + plt2_zmass_u_afterc3->Integral(bin_start, bin_end) + plt2_zmass_d_afterc3->Integral(bin_start, bin_end);
      //
      sig_WP2_loop_c3[i] = get_significance(N_sig2_c3, N_bkg2_c3);

      // WP3
      float N_sig3 = plt3_zmass_s_afterc4->Integral(bin_start, bin_end);
      float N_bkg3 = plt3_zmass_b_afterc4->Integral(bin_start, bin_end) + plt3_zmass_c_afterc4->Integral(bin_start, bin_end) + plt3_zmass_u_afterc4->Integral(bin_start, bin_end) + plt3_zmass_d_afterc4->Integral(bin_start, bin_end);
      //
      sig_WP3_loop[i] = get_significance(N_sig3, N_bkg3);
      //
      float N_sig3_c3 = plt3_zmass_s_afterc3->Integral(bin_start, bin_end);
      float N_bkg3_c3 = plt3_zmass_b_afterc3->Integral(bin_start, bin_end) + plt3_zmass_c_afterc3->Integral(bin_start, bin_end) + plt3_zmass_u_afterc3->Integral(bin_start, bin_end) + plt3_zmass_d_afterc3->Integral(bin_start, bin_end);
      //
      sig_WP3_loop_c3[i] = get_significance(N_sig3_c3, N_bkg3_c3);

      // WP4
      float N_sig4 = plt4_zmass_s_afterc4->Integral(bin_start, bin_end);
      float N_bkg4 = plt4_zmass_b_afterc4->Integral(bin_start, bin_end) + plt4_zmass_c_afterc4->Integral(bin_start, bin_end) + plt4_zmass_u_afterc4->Integral(bin_start, bin_end) + plt4_zmass_d_afterc4->Integral(bin_start, bin_end);
      //
      sig_WP4_loop[i] = get_significance(N_sig4, N_bkg4);      
      //
      float N_sig4_c3 = plt4_zmass_s_afterc3->Integral(bin_start, bin_end);
      float N_bkg4_c3 = plt4_zmass_b_afterc3->Integral(bin_start, bin_end) + plt4_zmass_c_afterc3->Integral(bin_start, bin_end) + plt4_zmass_u_afterc3->Integral(bin_start, bin_end) + plt4_zmass_d_afterc3->Integral(bin_start, bin_end);
      //
      sig_WP4_loop_c3[i] = get_significance(N_sig4_c3, N_bkg4_c3);

      //
      cout<<"WP \t N_sig \t \t N_bkg \t \t Significance \t Luminosity(nb-1)"<<endl;
      cout<<"1 \t "<<N_sig1<<" \t "<<N_bkg1<<" \t "<<sig_WP1_loop[i]<<" \t \t "<<luminosity_loop[i]<<endl;
      cout<<"2 \t "<<N_sig2<<" \t "<<N_bkg2<<" \t "<<sig_WP2_loop[i]<<" \t \t "<<luminosity_loop[i]<<endl;
      cout<<"3 \t "<<N_sig3<<" \t "<<N_bkg3<<" \t "<<sig_WP3_loop[i]<<" \t \t "<<luminosity_loop[i]<<endl;
      cout<<"4 \t "<<N_sig4<<" \t "<<N_bkg4<<" \t "<<sig_WP4_loop[i]<<" \t \t "<<luminosity_loop[i]<<endl;
      //
      cout<<"with only s vs bc tag"<<endl;
      cout<<"WP \t N_sig \t \t N_bkg \t \t Significance \t Luminosity(nb-1)"<<endl;
      cout<<"1 \t "<<N_sig1_c3<<" \t "<<N_bkg1_c3<<" \t "<<sig_WP1_loop_c3[i]<<" \t \t "<<luminosity_loop[i]<<endl;
      cout<<"2 \t "<<N_sig2_c3<<" \t "<<N_bkg2_c3<<" \t "<<sig_WP2_loop_c3[i]<<" \t \t "<<luminosity_loop[i]<<endl;
      cout<<"3 \t "<<N_sig3_c3<<" \t "<<N_bkg3_c3<<" \t "<<sig_WP3_loop_c3[i]<<" \t \t "<<luminosity_loop[i]<<endl;
      cout<<"4 \t "<<N_sig4_c3<<" \t "<<N_bkg4_c3<<" \t "<<sig_WP4_loop_c3[i]<<" \t \t "<<luminosity_loop[i]<<endl;
    }
  
  TCanvas *c_sig_WP1 = new TCanvas("c_sig_WP1","",850,700);
  gPad->SetGrid();
  TGraph* g_sig_WP1 = new TGraph(plot_entries,luminosity_loop,sig_WP1_loop);
  TGraph* g_sig_WP2 = new TGraph(plot_entries,luminosity_loop,sig_WP2_loop);
  TGraph* g_sig_WP3 = new TGraph(plot_entries,luminosity_loop,sig_WP3_loop);
  TGraph* g_sig_WP4 = new TGraph(plot_entries,luminosity_loop,sig_WP4_loop);
  g_sig_WP1->SetName("g_sig_WP1");
  g_sig_WP2->SetName("g_sig_WP2");
  g_sig_WP3->SetName("g_sig_WP3");
  g_sig_WP4->SetName("g_sig_WP4");
  g_sig_WP1->SetTitle(";Luminosity [nb^{-1}];Significance [#sigma]");
  g_sig_WP2->SetTitle(";Luminosity [nb^{-1}];Significance [#sigma]");
  g_sig_WP3->SetTitle(";Luminosity [nb^{-1}];Significance [#sigma]");
  g_sig_WP4->SetTitle(";Luminosity [nb^{-1}];Significance [#sigma]");
  //
  g_sig_WP1->SetMarkerStyle(20);
  g_sig_WP2->SetMarkerStyle(20);
  g_sig_WP3->SetMarkerStyle(20);
  g_sig_WP4->SetMarkerStyle(20);
  //
  g_sig_WP1->SetMarkerColor(b_color);
  g_sig_WP2->SetMarkerColor(kPink);
  g_sig_WP3->SetMarkerColor(s_color);
  g_sig_WP4->SetMarkerColor(kViolet);
  //
  g_sig_WP1->SetLineColor(b_color);
  g_sig_WP2->SetLineColor(kPink);
  g_sig_WP3->SetLineColor(s_color);
  g_sig_WP4->SetLineColor(kViolet);
  c_sig_WP1->SetLogx();
  g_sig_WP3->Draw("ACP");
  g_sig_WP2->Draw("CP SAME");
  g_sig_WP1->Draw("CP SAME");
  g_sig_WP4->Draw("CP SAME");

  // offsets
  // offset margins
  c_sig_WP1->SetTopMargin(0.07);
  c_sig_WP1->SetBottomMargin(0.13);  
  // offset x axis labels
  g_sig_WP3->GetXaxis()->SetLabelOffset(0.02);
  g_sig_WP3->GetXaxis()->SetTitleOffset(1.4);

  // Add a legend to the plot
  TLegend *legend_1 = new TLegend(0.78, 0.34, 0.87, 0.54);
  legend_1->AddEntry(g_sig_WP1, "WP1", "lp C");
  legend_1->AddEntry(g_sig_WP2, "WP2", "lp C");
  legend_1->AddEntry(g_sig_WP3, "WP3", "lp C");
  legend_1->AddEntry(g_sig_WP4, "WP4", "lp C");
  legend_1->Draw();
  //
  TLatex* text_1 = new TLatex();
  text_1->SetNDC();
  text_1->SetTextAlign(12);
  text_1->SetTextFont(42);
  text_1->SetTextSize(0.029);
  text_1->DrawLatex(0.14, 0.89, "#bf{FCC-ee Simulation (Delphes)}");
  text_1->DrawLatex(0.14, 0.85, "e^{+}e^{-}#rightarrow Z #rightarrow jj, #sqrt{s}=91.2 GeV");
  text_1->DrawLatex(0.14, 0.81, "\"exclusive\" Durham k_{t} algorithm, n_{jets}= 2");
  // text_1->DrawLatex(0.15, 0.78, luminosity.c_str());
  text_1->DrawLatex(0.14, 0.78, "|p| > 20 GeV, |cos(#theta)| < 0.97");
  text_1->DrawLatex(0.14, 0.75, "#bf{WP}: ");
  text_1->DrawLatex(0.2, 0.75, "#it{s} vs #it{bc}");
  text_1->DrawLatex(0.2, 0.72, "#it{s} vs #it{ud}");
  //
  // Add a horizontal line at y = 5
  float yValue = 5.0;
  TLine *yline = new TLine();
  yline->SetLineWidth(2);
  yline->SetLineColor(kBlack);
  yline->SetLineStyle(2);
  yline->DrawLine(3.2, yValue, 1650, yValue);
  // Add a vertical line for WP1
  float xValue1 = 10;
  TLine *xline1 = new TLine();
  xline1->SetLineWidth(2);
  xline1->SetLineColor(kBlack);
  xline1->SetLineStyle(2);
  xline1->DrawLine(xValue1, c_sig_WP1->GetUymin()+1.1, xValue1, yValue);
  // Add a vertical line for WP2
  float xValue2 = 19.4;
  TLine *xline2 = new TLine();
  xline2->SetLineWidth(2);
  xline2->SetLineColor(kBlack);
  xline2->SetLineStyle(2);
  xline2->DrawLine(xValue2, c_sig_WP1->GetUymin()+1.1, xValue2, yValue);
  // Add a vertical line for WP3
  float xValue3 = 60;
  TLine *xline3 = new TLine();
  xline3->SetLineWidth(2);
  xline3->SetLineColor(kBlack);
  xline3->SetLineStyle(2);
  xline3->DrawLine(xValue3, c_sig_WP1->GetUymin()+1.1, xValue3, yValue);
  // Add a vertical line for WP4
  float xValue4 = 1180;
  TLine *xline4 = new TLine();
  xline3->SetLineWidth(2);
  xline3->SetLineColor(kBlack);
  xline3->SetLineStyle(2);
  xline3->DrawLine(xValue4, c_sig_WP1->GetUymin()+1.1, xValue4, yValue);
  //
  TMarker *marker1 = new TMarker(10, 1.1, 20);
  marker1->SetMarkerSize(0.75);
  marker1->Draw();
  TMarker *marker2 = new TMarker(19.4, 1.1, 20);
  marker2->SetMarkerSize(0.75);
  marker2->Draw();
  TMarker *marker3 = new TMarker(60, 1.1, 20);
  marker3->SetMarkerSize(0.75);
  marker3->Draw();
  TMarker *marker4 = new TMarker(1180, 1.1, 20);
  marker4->SetMarkerSize(0.75);
  marker4->Draw();
  //
  text_1->SetTextSize(0.026);
  //text_1->DrawLatex(0.16, 0.085, "14.7"); // WP1
  text_1->DrawLatex(0.315, 0.115, "19.4"); // WP2
  text_1->DrawLatex(0.47, 0.115, "60"); // WP3
  text_1->DrawLatex(0.842, 0.115, "1180"); // WP4
  //
  c_sig_WP1->Update();
  //
  // TCanvas *c_sig_WP2 = new TCanvas("c_sig_WP2","",850,700);
  // gPad->SetGrid();
  // TGraph* g_sig_WP2 = new TGraph(plot_entries,luminosity_loop,sig_WP2_loop);
  // g_sig_WP2->SetName("g_sig_WP2");
  // g_sig_WP2->SetTitle("#bf{FCC-ee Simulation (Delphes)} (WP2);Luminosity [nb^{-1}];Significance");
  // g_sig_WP2->SetMarkerStyle(20);
  // c_sig_WP2->SetLogx();
  // g_sig_WP2->Draw("ACP");
  // //
  // TCanvas *c_sig_WP3 = new TCanvas("c_sig_WP3","",850,700);
  // gPad->SetGrid();
  // TGraph* g_sig_WP3 = new TGraph(plot_entries,luminosity_loop,sig_WP3_loop);
  // g_sig_WP3->SetName("g_sig_WP3");
  // g_sig_WP3->SetTitle("#bf{FCC-ee Simulation (Delphes)} (WP3);Luminosity [nb^{-1}];Significance");
  // g_sig_WP3->SetMarkerStyle(20);
  // c_sig_WP3->SetLogx();
  // g_sig_WP3->Draw("ACP");
  // //
  // TCanvas *c_sig_WP4 = new TCanvas("c_sig_WP4","",950,700);
  // gPad->SetGrid();
  // TGraph* g_sig_WP4 = new TGraph(plot_entries,luminosity_loop,sig_WP4_loop);
  // g_sig_WP4->SetName("g_sig_WP4");
  // g_sig_WP4->SetTitle("#bf{FCC-ee Simulation (Delphes)} (WP4);Luminosity [nb^{-1}];Significance");
  // g_sig_WP4->SetMarkerStyle(20);
  // c_sig_WP4->SetLogx();
  // g_sig_WP4->Draw("ACP");
  //
  TCanvas *c_sig_WP1_c3 = new TCanvas("c_sig_WP1_c3","",850,700);
  gPad->SetGrid();
  TGraph* g_sig_WP1_c3 = new TGraph(plot_entries,luminosity_loop,sig_WP1_loop_c3);
  g_sig_WP1_c3->SetName("g_sig_WP1_c3");
  g_sig_WP1_c3->SetTitle("#bf{FCC-ee Simulation (Delphes)} (WP1 only sVbc);Luminosity [nb^{-1}];Significance");
  g_sig_WP1_c3->SetMarkerStyle(20);
  g_sig_WP1_c3->Draw("ACP");
  //
  TCanvas *c_sig_WP2_c3 = new TCanvas("c_sig_WP2_c3","",850,700);
  gPad->SetGrid();
  TGraph* g_sig_WP2_c3 = new TGraph(plot_entries,luminosity_loop,sig_WP2_loop_c3);
  g_sig_WP2_c3->SetName("g_sig_WP2_c3");
  g_sig_WP2_c3->SetTitle("#bf{FCC-ee Simulation (Delphes)} (WP2 only sVbc);Luminosity [nb^{-1}];Significance");
  g_sig_WP2_c3->SetMarkerStyle(20);
  g_sig_WP2_c3->Draw("ACP");
  //
  TCanvas *c_sig_WP3_c3 = new TCanvas("c_sig_WP3_c3","",850,700);
  gPad->SetGrid();
  TGraph* g_sig_WP3_c3 = new TGraph(plot_entries,luminosity_loop,sig_WP3_loop_c3);
  g_sig_WP3_c3->SetName("g_sig_WP3_c3");
  g_sig_WP3_c3->SetTitle("#bf{FCC-ee Simulation (Delphes)} (WP3 only sVbc);Luminosity [nb^{-1}];Significance");
  g_sig_WP3_c3->SetMarkerStyle(20);
  g_sig_WP3_c3->Draw("ACP");
  //
  TCanvas *c_sig_WP4_c3 = new TCanvas("c_sig_WP4_c3","",950,700);
  gPad->SetGrid();
  TGraph* g_sig_WP4_c3 = new TGraph(plot_entries,luminosity_loop,sig_WP4_loop_c3);
  g_sig_WP4_c3->SetName("g_sig_WP4_c3");
  g_sig_WP4_c3->SetTitle("#bf{FCC-ee Simulation (Delphes)} (WP4 only sVbc);Luminosity [nb^{-1}];Significance");
  g_sig_WP4_c3->SetMarkerStyle(20);
  g_sig_WP4_c3->Draw("ACP");

  // save plots
  //
  c_sig_WP1->Print("plots_zpeak_125ab_20240319/sig_WP_all.pdf");
  c_sig_WP1->Print("plots_zpeak_125ab_20240319/sig_WP_all.png");
  //
  // c_sig_WP1->Print("plots_zpeak_125ab_20230928_151948/sig_WP1.pdf");
  // c_sig_WP1->Print("plots_zpeak_125ab_20230928_151948/sig_WP1.png");
  // c_sig_WP1->SetLogy();
  // c_sig_WP1->Print("plots_zpeak_125ab_20230928_151948/sig_WP1_log.pdf");
  // c_sig_WP1->Print("plots_zpeak_125ab_20230928_151948/sig_WP1_log.png");
  // //
  // c_sig_WP2->Print("plots_zpeak_125ab_20230928_151948/sig_WP2.pdf");
  // c_sig_WP2->Print("plots_zpeak_125ab_20230928_151948/sig_WP2.png");
  // c_sig_WP2->SetLogy();
  // c_sig_WP2->Print("plots_zpeak_125ab_20230928_151948/sig_WP2_log.pdf");
  // c_sig_WP2->Print("plots_zpeak_125ab_20230928_151948/sig_WP2_log.png");
  // //
  // c_sig_WP3->Print("plots_zpeak_125ab_20230928_151948/sig_WP3.pdf");
  // c_sig_WP3->Print("plots_zpeak_125ab_20230928_151948/sig_WP3.png");
  // c_sig_WP3->SetLogy();
  // c_sig_WP3->Print("plots_zpeak_125ab_20230928_151948/sig_WP3_log.pdf");
  // c_sig_WP3->Print("plots_zpeak_125ab_20230928_151948/sig_WP3_log.png");
  // //
  // c_sig_WP4->Print("plots_zpeak_125ab_20230928_151948/sig_WP4.pdf");
  // c_sig_WP4->Print("plots_zpeak_125ab_20230928_151948/sig_WP4.png");
  // c_sig_WP4->SetLogy();
  // c_sig_WP4->Print("plots_zpeak_125ab_20230928_151948/sig_WP4_log.pdf");
  // c_sig_WP4->Print("plots_zpeak_125ab_20230928_151948/sig_WP4_log.png");
  //
  c_sig_WP1_c3->Print("plots_zpeak_125ab_20240319/sig_WP1_c3.pdf");
  c_sig_WP1_c3->Print("plots_zpeak_125ab_20240319/sig_WP1_c3.png");
  // c_sig_WP1_c3->SetLogy();
  // c_sig_WP1_c3->Print("plots_zpeak_125ab_20240319/sig_WP1_c3_log.pdf");
  // c_sig_WP1_c3->Print("plots_zpeak_125ab_20240319/sig_WP1_c3_log.png");
  //
  c_sig_WP2_c3->Print("plots_zpeak_125ab_20240319/sig_WP2_c3.pdf");
  c_sig_WP2_c3->Print("plots_zpeak_125ab_20240319/sig_WP2_c3.png");
  // c_sig_WP2_c3->SetLogy();
  // c_sig_WP2_c3->Print("plots_zpeak_125ab_20230928_151948/sig_WP2_c3_log.pdf");
  // c_sig_WP2_c3->Print("plots_zpeak_125ab_20230928_151948/sig_WP2_c3_log.png");
  //
  c_sig_WP3_c3->Print("plots_zpeak_125ab_20240319/sig_WP3_c3.pdf");
  c_sig_WP3_c3->Print("plots_zpeak_125ab_20240319/sig_WP3_c3.png");
  // c_sig_WP3_c3->SetLogy();
  // c_sig_WP3_c3->Print("plots_zpeak_125ab_20230928_151948/sig_WP3_c3_log.pdf");
  // c_sig_WP3_c3->Print("plots_zpeak_125ab_20230928_151948/sig_WP3_c3_log.png");
  //
  c_sig_WP4_c3->Print("plots_zpeak_125ab_20240319/sig_WP4_c3.pdf");
  c_sig_WP4_c3->Print("plots_zpeak_125ab_20240319/sig_WP4_c3.png");
  // c_sig_WP4_c3->SetLogy();
  // c_sig_WP4_c3->Print("plots_zpeak_125ab_20230928_151948/sig_WP4_c3_log.pdf");
  // c_sig_WP4_c3->Print("plots_zpeak_125ab_20230928_151948/sig_WP4_c3_log.png");

  /////////////////////////////////////////
  
  // close files after extracting histograms
  h_WP1->Close();
  h_WP2->Close();
  h_WP3->Close();
  h_WP4->Close();
  
  cout<<"files closed"<<endl;
  cout<<"DONE"<<endl;
  return -1;
}
