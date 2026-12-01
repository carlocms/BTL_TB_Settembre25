#include <TFile.h>
#include <TKey.h>
#include <TF1.h>
#include <TH1F.h>
#include <TH1D.h>
#include <TGraphErrors.h>
#include <TLine.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>

#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>
#include <regex>
#include <algorithm>
#include <cmath>
#include <limits>

struct ChannelSlopePoint
{
  int barID = -1;
  std::string side;
  double value = 0.;
  double error = 0.;
};

struct AWCSlopeCollection
{
  std::vector<double> all;
  std::vector<double> left;
  std::vector<double> right;
  std::vector<ChannelSlopePoint> channels;
};

std::pair<double,double> GetAutomaticRange(const std::vector<double>& values)
{
  if(values.empty())
    return {-1.,1.};

  const auto minmax = std::minmax_element(values.begin(),values.end());

  double xmin = *minmax.first;
  double xmax = *minmax.second;
  double width = xmax - xmin;

  if(width <= 0.)
  {
    const double scale = std::max(1.,std::abs(xmin));
    xmin -= 0.15*scale;
    xmax += 0.15*scale;
    return {xmin,xmax};
  }

  const double padding = 0.15*width;
  xmin -= padding;
  xmax += padding;

  return {xmin,xmax};
}

void DrawGlobalDistribution(
  const int ith2,
  const double Vov,
  const int energyBin,
  const std::vector<double>& values,
  const std::string& outputDir,
  TFile* outputFile)
{
  if(values.empty())
    return;

  const auto range = GetAutomaticRange(values);
  const int nBins = 20;

  TH1F* h = new TH1F(
    Form("h1_awcSlope_all_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),
    Form("i_{th2} = %d DAC;Linear-fit slope p_{1} [ps/ADC];Channels",ith2),
    nBins,range.first,range.second
  );

  for(const double value : values)
    h->Fill(value);

  h->SetStats(0);
  h->SetLineWidth(2);

  TCanvas* c = new TCanvas(
    Form("c_awcSlope_all_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),
    "",800,650
  );

  h->SetMaximum(1.25*h->GetMaximum());
  h->Draw("HIST");

  TLegend* leg = new TLegend(0.55,0.68,0.88,0.87);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.032);
  leg->AddEntry(h,"All channels","l");
  leg->AddEntry((TObject*)0,Form("N = %.0f",h->GetEntries()),"");
  leg->AddEntry((TObject*)0,Form("Mean = %.3f ps/ADC",h->GetMean()),"");
  leg->AddEntry((TObject*)0,Form("RMS = %.3f ps/ADC",h->GetRMS()),"");
  leg->Draw();

  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.038);
  latex.DrawLatex(0.16,0.92,Form("V_{OV} = %.2f V, energyBin%02d",Vov,energyBin));

  c->SaveAs(Form("%s/awcSlope_all_th%02d_Vov%.2f_energyBin%02d.png",
                 outputDir.c_str(),ith2,Vov,energyBin));
  c->SaveAs(Form("%s/awcSlope_all_th%02d_Vov%.2f_energyBin%02d.pdf",
                 outputDir.c_str(),ith2,Vov,energyBin));

  if(outputFile)
  {
    outputFile->cd();
    h->Write();
    c->Write();
  }

  delete leg;
  delete c;
  delete h;
}

void DrawSideDistributions(
  const int ith2,
  const double Vov,
  const int energyBin,
  const std::vector<double>& valuesL,
  const std::vector<double>& valuesR,
  const std::string& outputDir,
  TFile* outputFile)
{
  if(valuesL.empty() && valuesR.empty())
    return;

  std::vector<double> combined = valuesL;
  combined.insert(combined.end(),valuesR.begin(),valuesR.end());

  const auto range = GetAutomaticRange(combined);
  const int nBins = 20;

  TH1F* hL = new TH1F(
    Form("h1_awcSlope_L_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),
    Form("i_{th2} = %d DAC;Linear-fit slope p_{1} [ps/ADC];Channels",ith2),
    nBins,range.first,range.second
  );

  TH1F* hR = new TH1F(
    Form("h1_awcSlope_R_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),
    Form("i_{th2} = %d DAC;Linear-fit slope p_{1} [ps/ADC];Channels",ith2),
    nBins,range.first,range.second
  );

  for(const double value : valuesL) hL->Fill(value);
  for(const double value : valuesR) hR->Fill(value);

  hL->SetStats(0);
  hR->SetStats(0);

  hL->SetLineColor(kBlue+1);
  hR->SetLineColor(kRed+1);
  hL->SetLineWidth(3);
  hR->SetLineWidth(3);

  TCanvas* c = new TCanvas(
    Form("c_awcSlope_LR_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),
    "",800,650
  );

  const double ymax = std::max(hL->GetMaximum(),hR->GetMaximum());
  hL->SetMaximum(1.30*ymax);

  hL->Draw("HIST");
  hR->Draw("HIST SAME");

  TLegend* leg = new TLegend(0.48,0.62,0.88,0.87);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.030);

  leg->AddEntry(hL,Form("L: N=%.0f, mean=%.3f, RMS=%.3f",
                       hL->GetEntries(),hL->GetMean(),hL->GetRMS()),"l");
  leg->AddEntry(hR,Form("R: N=%.0f, mean=%.3f, RMS=%.3f",
                       hR->GetEntries(),hR->GetMean(),hR->GetRMS()),"l");
  leg->Draw();

  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.038);
  latex.DrawLatex(0.16,0.92,Form("V_{OV} = %.2f V, energyBin%02d",Vov,energyBin));

  c->SaveAs(Form("%s/awcSlope_LR_th%02d_Vov%.2f_energyBin%02d.png",
                 outputDir.c_str(),ith2,Vov,energyBin));
  c->SaveAs(Form("%s/awcSlope_LR_th%02d_Vov%.2f_energyBin%02d.pdf",
                 outputDir.c_str(),ith2,Vov,energyBin));

  if(outputFile)
  {
    outputFile->cd();
    hL->Write();
    hR->Write();
    c->Write();
  }

  delete leg;
  delete c;
  delete hL;
  delete hR;
}


// ============================================================================
// Draw linear-fit slope p1 channel by channel.
//
// Channel order:
//   00L, 00R, 01L, 01R, ..., 15L, 15R
//
// Statistics are computed over all available channels (nominally 32):
//   mean, RMS, relative RMS = 100*RMS/|mean|.
//
// Requested style:
//   L channels -> red markers
//   R channels -> blue markers
//   all-channel mean -> black dashed horizontal line
// ============================================================================
void DrawChannelSlopePlot(
  const int ith2,
  const double Vov,
  const int energyBin,
  const std::vector<ChannelSlopePoint>& channelValues,
  const std::string& outputDir,
  TFile* outputFile)
{
  if(channelValues.empty())
    return;

  // --------------------------------------------------------------------------
  // All-channel statistics
  // --------------------------------------------------------------------------
  double mean = 0.;

  for(const auto& point : channelValues)
    mean += point.value;

  mean /= static_cast<double>(channelValues.size());

  double variance = 0.;

  for(const auto& point : channelValues)
    variance += (point.value-mean)*(point.value-mean);

  variance /= static_cast<double>(channelValues.size());

  const double rms = std::sqrt(std::max(0.,variance));

  const double relativeRMS =
    (std::abs(mean) > 1.e-12) ?
    100.*rms/std::abs(mean) :
    0.;

  // --------------------------------------------------------------------------
  // Automatic Y range including fit uncertainties and mean line
  // --------------------------------------------------------------------------
  double ymin = std::numeric_limits<double>::max();
  double ymax = -std::numeric_limits<double>::max();

  for(const auto& point : channelValues)
  {
    ymin = std::min(ymin,point.value-std::abs(point.error));
    ymax = std::max(ymax,point.value+std::abs(point.error));
  }

  ymin = std::min(ymin,mean);
  ymax = std::max(ymax,mean);

  if(!(ymax > ymin))
  {
    const double scale = std::max(1.,std::abs(mean));
    ymin = mean-0.15*scale;
    ymax = mean+0.15*scale;
  }
  else
  {
    const double span = ymax-ymin;
    ymin -= 0.18*span;
    ymax += 0.25*span;
  }

  // --------------------------------------------------------------------------
  // Separate L and R graphs
  // --------------------------------------------------------------------------
  TGraphErrors* graphL = new TGraphErrors();
  TGraphErrors* graphR = new TGraphErrors();
  graphL->SetName(Form("g_awcSlope_L_vs_channel_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin));
  graphR->SetName(Form("g_awcSlope_R_vs_channel_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin));
  
  int pointL = 0;
  int pointR = 0;

  for(const auto& point : channelValues)
  {
    const int channel =
      2*point.barID + (point.side == "R" ? 1 : 0);

    if(point.side == "L")
    {
      graphL->SetPoint(pointL,channel,point.value);
      graphL->SetPointError(pointL,0.,point.error);
      ++pointL;
    }
    else if(point.side == "R")
    {
      graphR->SetPoint(pointR,channel,point.value);
      graphR->SetPointError(pointR,0.,point.error);
      ++pointR;
    }
  }

  // User-requested colors: L red, R blue.
  graphL->SetMarkerStyle(20);
  graphL->SetMarkerSize(1.05);
  graphL->SetMarkerColor(kRed+1);
  graphL->SetLineColor(kRed+1);

  graphR->SetMarkerStyle(21);
  graphR->SetMarkerSize(1.05);
  graphR->SetMarkerColor(kBlue+1);
  graphR->SetLineColor(kBlue+1);

  // --------------------------------------------------------------------------
  // Frame with explicit channel labels
  // --------------------------------------------------------------------------
  TH1D* frame = new TH1D(Form("frame_awcSlope_vs_channel_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),";DUT channel;Linear-fit slope p_{1} [ps/ADC]",32,-0.5,31.5);
    
  frame->SetStats(0);
  frame->SetMinimum(ymin);
  frame->SetMaximum(ymax);

  for(int bar = 0; bar < 16; ++bar)
  {
    frame->GetXaxis()->SetBinLabel(2*bar+1,Form("%02dL",bar));
    frame->GetXaxis()->SetBinLabel(2*bar+2,Form("%02dR",bar));
  }

  // --------------------------------------------------------------------------
  // Canvas
  // --------------------------------------------------------------------------
  TCanvas* canvas = new TCanvas(Form("c_awcSlope_vs_channel_th%02d_Vov%.2f_energyBin%02d",ith2,Vov,energyBin),"",1250,650);
  canvas->SetBottomMargin(0.17);
  canvas->SetLeftMargin(0.11);
  canvas->SetRightMargin(0.04);
  canvas->SetGridy();

  frame->Draw("AXIS");
  frame->GetXaxis()->LabelsOption("v");

  graphL->Draw("P SAME");
  graphR->Draw("P SAME");

  // --------------------------------------------------------------------------
  // All-channel mean line
  // --------------------------------------------------------------------------
  TLine* meanLine = new TLine(-0.5,mean,31.5,mean);
  meanLine->SetLineColor(kBlack);
  meanLine->SetLineStyle(2);
  meanLine->SetLineWidth(2);
  meanLine->Draw("SAME");

  // --------------------------------------------------------------------------
  // Legend: mean, RMS and relative RMS are all computed using the full module.
  // --------------------------------------------------------------------------
  TLegend* legend = new TLegend(0.62,0.66,0.91,0.89);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.031);

  legend->AddEntry(graphL,"L channels","pe");
  legend->AddEntry(graphR,"R channels","pe");
  legend->AddEntry(meanLine,Form("Mean = %.4f ps/ADC",mean),"l");
  legend->AddEntry((TObject*)0,Form("RMS = %.4f ps/ADC",rms),"");
  legend->AddEntry((TObject*)0,Form("RMS / |Mean| = %.1f%%",relativeRMS),"");
  legend->Draw();

  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.036);
  latex.DrawLatex(0.13,0.92,Form("i_{th2} = %d DAC, V_{OV} = %.2f V, energyBin%02d",ith2,Vov,energyBin));
  
  // --------------------------------------------------------------------------
  // Save
  // --------------------------------------------------------------------------
  canvas->SaveAs(Form("%s/awcSlope_vs_channel_th%02d_Vov%.2f_energyBin%02d.png",outputDir.c_str(),ith2,Vov,energyBin));
  canvas->SaveAs(Form("%s/awcSlope_vs_channel_th%02d_Vov%.2f_energyBin%02d.pdf",outputDir.c_str(),ith2,Vov,energyBin)); 
  
  if(outputFile)
  {
    outputFile->cd();
    graphL->Write();
    graphR->Write();
    canvas->Write();
  }

  std::cout
    << "  Channel plot statistics:"
    << " N=" << channelValues.size()
    << " mean=" << mean << " ps/ADC"
    << " RMS=" << rms << " ps/ADC"
    << " relative RMS=" << relativeRMS << "%"
    << std::endl;

  delete legend;
  delete meanLine;
  delete canvas;
  delete frame;
  delete graphL;
  delete graphR;
}

void plotAmplitudeWalkSlopeDistributions(
  const char* inputFileName,
  const char* outputDirName = "awcSlopeDistributions",
  const double selectedVov = 3.00,
  const int selectedEnergyBin = 1)
{
  gStyle->SetOptStat(0);

  TFile* inputFile = TFile::Open(inputFileName,"READ");

  if(!inputFile || inputFile->IsZombie())
  {
    std::cerr << "[ERROR] Cannot open input file: " << inputFileName << std::endl;
    return;
  }

  const std::string outputDir(outputDirName);
  gSystem->mkdir(outputDir.c_str(),true);

  TFile* outputFile = TFile::Open(Form("%s/awcSlopeDistributions.root",outputDir.c_str()),"RECREATE");
  const std::regex fitRegex("^f_p1_deltaT_t([LR])_tAveRefCor_vs_e([LR])_bar([0-9]+)_Vov([0-9]+\\.[0-9]+)_th([0-9]+)_energyBin([0-9]+)$");
   
  std::map<int,AWCSlopeCollection> slopesByThreshold;
  std::set<std::string> processedNames;

  TIter next(inputFile->GetListOfKeys());
  TKey* key = nullptr;

  while((key = static_cast<TKey*>(next())))
  {
    const std::string name = key->GetName();

    if(processedNames.count(name))
      continue;

    processedNames.insert(name);

    std::smatch match;

    if(!std::regex_match(name,match,fitRegex))
      continue;

    const std::string timeSide = match[1];
    const std::string energySide = match[2];

    if(timeSide != energySide)
      continue;

    const int barID = std::stoi(match[3]);
    const double Vov = std::stod(match[4]);
    const int ith2 = std::stoi(match[5]);
    const int energyBin = std::stoi(match[6]);

    if(std::fabs(Vov-selectedVov) > 1.e-4)
      continue;

    if(energyBin != selectedEnergyBin)
      continue;

    TF1* fit = dynamic_cast<TF1*>(inputFile->Get(name.c_str()));

    if(!fit)
    {
      std::cerr << "[WARNING] Cannot read fit: " << name << std::endl;
      continue;
    }

    if(fit->GetNpar() < 2)
    {
      std::cerr << "[WARNING] Fit has fewer than 2 parameters: " << name << std::endl;
      continue;
    }

    const double slope = fit->GetParameter(1);
    const double slopeError = std::abs(fit->GetParError(1));

    if(!std::isfinite(slope) || !std::isfinite(slopeError))
      continue;

    slopesByThreshold[ith2].all.push_back(slope);

    if(timeSide == "L")
      slopesByThreshold[ith2].left.push_back(slope);

    if(timeSide == "R")
      slopesByThreshold[ith2].right.push_back(slope);

    ChannelSlopePoint channelPoint;
    channelPoint.barID = barID;
    channelPoint.side = timeSide;
    channelPoint.value = slope;
    channelPoint.error = slopeError;

    slopesByThreshold[ith2].channels.push_back(channelPoint);

    std::cout
      << "ith2=" << ith2
      << "  bar=" << barID
      << "  side=" << timeSide
      << "  p1=" << slope
      << " ps/ADC"
      << std::endl;
  }

  if(slopesByThreshold.empty())
  {
    std::cerr
      << "[ERROR] No matching AWC fit functions found.\n"
      << "Check selectedVov, selectedEnergyBin and ROOT object names."
      << std::endl;

    outputFile->Close();
    inputFile->Close();
    delete outputFile;
    delete inputFile;
    return;
  }

  std::cout
    << "\n============================================================\n"
    << "Amplitude-walk linear-fit slope summary\n"
    << "============================================================\n";

  for(const auto& item : slopesByThreshold)
  {
    const int ith2 = item.first;
    const AWCSlopeCollection& collection = item.second;

    std::cout
      << "ith2 = " << ith2
      << " DAC"
      << "   N(all)=" << collection.all.size()
      << "   N(L)=" << collection.left.size()
      << "   N(R)=" << collection.right.size()
      << std::endl;

    if(collection.all.size() != 32)
    {
      std::cout
        << "  [WARNING] Expected 32 module channels, found "
        << collection.all.size()
        << std::endl;
    }

    DrawGlobalDistribution(ith2,selectedVov,selectedEnergyBin,collection.all,outputDir,outputFile);
    DrawSideDistributions(ith2,selectedVov,selectedEnergyBin,collection.left,collection.right,outputDir,outputFile);
    DrawChannelSlopePlot(ith2,selectedVov,selectedEnergyBin,collection.channels,outputDir,outputFile);
  }  

  outputFile->Write();
  outputFile->Close();
  inputFile->Close();

  delete outputFile;
  delete inputFile;

  std::cout << "\n[INFO] Plots written to: "  << outputDir << std::endl;
}
