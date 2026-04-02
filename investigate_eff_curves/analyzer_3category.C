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
#include "ROOT/RVec.hxx"
#include <TFile.h>
#include <TTree.h>
#include <TBranch.h>
#include <TH1D.h>

#include <TCanvas.h>
#include <TLegend.h>

using namespace std;

int main()
{
  string inputfile = "/home/kunal/FCCee/Zqq_features/investigate_zpeak_shoulder/chunk_10_wflavs_alldefns.root";
  TFile* file = new TFile(inputfile.c_str(),"READ");
  TTree* tree1 = (TTree*) file->Get("deepntuplizer/tree");

  // Loop through all the branches
  TObjArray* branches = tree1->GetListOfBranches();
  //  vector<TH1D*> hist_list;
  //    for (int i = 200; i < branches->GetEntries(); i++) {
  for (int i = 217; i < 219; i++)
    {
      TBranch* branch = (TBranch*)branches->At(i);
      TString branchName = branch->GetName();
      std::cout<<"on branch "<<branchName<<std::endl;

      TString branchToHist_high_pass = branchName+">>hist_high_pass(5,0,5)";
      TString branchToHist_mid_pass = branchName+">>hist_mid_pass(5,0,5)";
      TString branchToHist_low_pass = branchName+">>hist_low_pass(5,0,5)";
      TString branchToHist_high_fail = branchName+">>hist_high_fail(5,0,5)";
      TString branchToHist_mid_fail = branchName+">>hist_mid_fail(5,0,5)";
      TString branchToHist_low_fail = branchName+">>hist_low_fail(5,0,5)";

      tree1->Draw(branchToHist_high_pass, "jets_p>20 && abs(cos(jets_theta))<0.97 && isS==1 && predicted_Z[2]/(predicted_Z[2]+predicted_Z[3]+predicted_Z[4])>0.822 && jets_p>38");
      tree1->Draw(branchToHist_mid_pass, "jets_p>20 && abs(cos(jets_theta))<0.97 && isS==1 && predicted_Z[2]/(predicted_Z[2]+predicted_Z[3]+predicted_Z[4])>0.822 && jets_p<38 && jets_p>24");
      tree1->Draw(branchToHist_low_pass, "jets_p>20 && abs(cos(jets_theta))<0.97 && isS==1 && predicted_Z[2]/(predicted_Z[2]+predicted_Z[3]+predicted_Z[4])>0.822 && jets_p<24");
      tree1->Draw(branchToHist_high_fail, "jets_p>20 && abs(cos(jets_theta))<0.97 && isS==1 && predicted_Z[2]/(predicted_Z[2]+predicted_Z[3]+predicted_Z[4])<0.822 && jets_p>38");
      tree1->Draw(branchToHist_mid_fail, "jets_p>20 && abs(cos(jets_theta))<0.97 && isS==1 && predicted_Z[2]/(predicted_Z[2]+predicted_Z[3]+predicted_Z[4])<0.822 && jets_p<38 && jets_p>24");
      tree1->Draw(branchToHist_low_fail, "jets_p>20 && abs(cos(jets_theta))<0.97 && isS==1 && predicted_Z[2]/(predicted_Z[2]+predicted_Z[3]+predicted_Z[4])<0.822 && jets_p<24");
      
      // retreive the hists
      TH1F *hist_high_pass = (TH1F*)gDirectory->Get("hist_high_pass");
      TH1F *hist_mid_pass = (TH1F*)gDirectory->Get("hist_mid_pass");
      TH1F *hist_low_pass  = (TH1F*)gDirectory->Get("hist_low_pass");
      TH1F *hist_high_fail = (TH1F*)gDirectory->Get("hist_high_fail");
      TH1F *hist_mid_fail = (TH1F*)gDirectory->Get("hist_mid_fail");
      TH1F *hist_low_fail  = (TH1F*)gDirectory->Get("hist_low_fail");

      // chi2 test
      double chi2_high = hist_high_pass->Chi2Test(hist_high_fail);
      cout<<"chi^2_"<<branchName<<"(high): "<<chi2_high<<endl;
      double chi2_mid = hist_mid_pass->Chi2Test(hist_mid_fail);
      cout<<"chi^2_"<<branchName<<"(mid): "<<chi2_mid<<endl;
      double chi2_low = hist_low_pass->Chi2Test(hist_low_fail);
      cout<<"chi^2_"<<branchName<<"(low): "<<chi2_low<<endl;
      // kolmogorov test
      // double klmgrv = hist_high->KolmogorovTest(hist_low);
      // cout<<"#kolmogorov_"<<branchName<<": "<<klmgrv<<endl;
      
      TCanvas *can = new TCanvas("can","FCC-ee Delphes Simulation",700,700);
      hist_low_pass->SetLineColor(kRed);
      hist_low_pass->DrawNormalized();
      hist_mid_pass->SetLineColor(kGreen);
      hist_mid_pass->DrawNormalized("hist SAME");
      hist_high_pass->DrawNormalized("hist SAME");
      auto legend = new TLegend(0.65,0.58,0.88,0.72);
      legend->AddEntry(hist_low_pass,"|p| < 24 GeV, s/(s+u+d) > 0.822","l C");
      legend->AddEntry(hist_mid_pass,"24 < |p| < 38 GeV, s/(s+u+d) > 0.822","l C");
      legend->AddEntry(hist_high_pass,"|p| > 38 GeV, s/(s+u+d) > 0.822","l C");
      legend->Draw();
      TString plotName = "plots_3category/"+branchName+".pdf";
      can->Print(plotName);
      //
      TCanvas *can2 = new TCanvas("can2","FCC-ee Delphes Simulation",700,700);
      hist_low_fail->SetLineColor(kRed);
      hist_low_fail->DrawNormalized();
      hist_low_pass->SetLineColor(kBlue);
      hist_low_pass->DrawNormalized("hist SAME");
      auto legend2 = new TLegend(0.65,0.58,0.88,0.72);
      legend2->AddEntry(hist_low_pass,"|p| < 24 GeV, s/(s+u+d) > 0.822","l C");
      legend2->AddEntry(hist_low_fail,"|p| < 24 GeV, s/(s+u+d) < 0.822","l C");
      legend2->Draw();
      plotName = "plots_3category/"+branchName+"_low.pdf";
      can2->Print(plotName);
      //
      TCanvas *can3 = new TCanvas("can3","FCC-ee Delphes Simulation",700,700);
      hist_high_fail->SetLineColor(kRed);
      hist_high_fail->DrawNormalized();
      hist_high_pass->DrawNormalized("hist SAME");
      auto legend3 = new TLegend(0.65,0.58,0.88,0.72);
      legend3->AddEntry(hist_high_pass,"|p| > 38 GeV, s/(s+u+d) > 0.822","l C");
      legend3->AddEntry(hist_high_fail,"|p| > 38 GeV, s/(s+u+d) < 0.822","l C");
      legend3->Draw();
      plotName = "plots_3category/"+branchName+"_high.pdf";
      can3->Print(plotName);
      //
      TCanvas *can4 = new TCanvas("can4","FCC-ee Delphes Simulation",700,700);
      hist_mid_fail->SetLineColor(kRed);
      hist_mid_fail->DrawNormalized();
      hist_mid_pass->SetLineColor(kBlue);
      hist_mid_pass->DrawNormalized("hist SAME");
      auto legend4 = new TLegend(0.65,0.58,0.88,0.72);
      legend4->AddEntry(hist_mid_pass,"24 < |p| < 38 GeV, s/(s+u+d) > 0.822","l C");
      legend4->AddEntry(hist_mid_fail,"24 < |p| < 38 GeV, s/(s+u+d) < 0.822","l C");
      legend4->Draw();
      plotName = "plots_3category/"+branchName+"_mid.pdf";
      can4->Print(plotName);
    }

  //
  // cout<<"plotting histograms now..."<<endl;
  // //
  // TCanvas *c1 = new TCanvas("c1","FCC-ee Delphes Simulation",700,700);
  // h_nCRP_high->Draw("hist");
  // h_nCRP_low->SetLineColor(kRed);
  // h_nCRP_low->Draw("hist SAME");
  // auto legend1 = new TLegend(0.7,0.58,0.85,0.72);
  // legend1->AddEntry(h_nCRP_low,"|p| < 35 GeV","l C");
  // legend1->AddEntry(h_nCRP_high,"|p| > 35 GeV","l C");
  // legend1->Draw();

  cout<<endl;
  return -1;
}
