
import os, ROOT
import cmsstyle as CMS

_sf_diphoton = 1.74 # runII
_sf_gjet = 0.92 # runII

class Plotter:
    def __init__(self, inputfile:str, phoid_type:str) -> None:
        self.inputfile = inputfile
        self.phoid_type = phoid_type
        self.CreateHistograms()
        # self.CreateFakePhotonPDF()
        
    def CreateHistograms(self)->None:
        inputfile = self.inputfile
        phoid_type = self.phoid_type
        # Check 'phoid_type' must be 'max' or 'min'
        if phoid_type not in ['max', 'maxphoid', 'min', 'minphoid']:
            raise ValueError(f"Invalid photon id type: {phoid_type}, please choose 'max' or 'min'")
        if phoid_type == 'max' or phoid_type == 'maxphoid':
            sample_name = 'maxphoid'
        else:
            sample_name = 'minphoid'
        
        self.file = ROOT.TFile(inputfile, "READ")
        
        self.h_data = self.file.Get(f"{sample_name}_data_histo")
        
        self.h_zh = self.file.Get(f"{sample_name}_zh_histo")
        self.h_wh = self.file.Get(f"{sample_name}_wh_histo")
        
        self.h_diphoton = self.file.Get(f"{sample_name}_diphoton_histo")
        self.h_origdiphoton = self.h_diphoton.Clone("h_origdiphoton")
        self.h_ggh = self.file.Get(f"{sample_name}_ggh_histo")
        self.h_tth = self.file.Get(f"{sample_name}_tth_histo")
        self.h_vbf = self.file.Get(f"{sample_name}_vbf_histo")
        self.h_DY = self.file.Get(f"{sample_name}_DY_histo")
        self.h_diboson = self.file.Get(f"{sample_name}_diboson_histo")
        self.h_top = self.file.Get(f"{sample_name}_top_histo")
        self.h_gjet = self.file.Get(f"{sample_name}_gjet_histo")
        self.h_origgjet = self.file.Get(f"{sample_name}_origgjet_histo")
         
        # Consider the scale factors
        self.h_diphoton.Scale(_sf_diphoton)
        self.h_gjet.Scale(_sf_gjet)
        self.h_zh.Scale(500.)
        self.h_wh.Scale(500.)
        
        # Create the total background
        self.bkg_tot_origin = self.h_origdiphoton.Clone("bkg_tot_origin")
        self.bkg_tot_origin.Add(self.h_ggh)
        self.bkg_tot_origin.Add(self.h_tth)
        self.bkg_tot_origin.Add(self.h_vbf)
        self.bkg_tot_origin.Add(self.h_DY)
        self.bkg_tot_origin.Add(self.h_diboson)
        self.bkg_tot_origin.Add(self.h_top)
        self.bkg_tot_origin.Add(self.h_origgjet)
        
        self.bkg_tot = self.h_diphoton.Clone("bkg_tot")
        self.bkg_tot.Add(self.h_ggh)
        self.bkg_tot.Add(self.h_tth)
        self.bkg_tot.Add(self.h_vbf)
        self.bkg_tot.Add(self.h_DY)
        self.bkg_tot.Add(self.h_diboson)
        self.bkg_tot.Add(self.h_top)
        self.bkg_tot.Add(self.h_gjet)
        
        # Create the ratio histogram
        self.h_ratio = self.h_data.Clone("ratio")
        self.h_ratio_origin = self.h_data.Clone("ratio_origin")
        self.h_ratio.Divide(self.bkg_tot)
        self.h_ratio_origin.Divide(self.bkg_tot_origin)
        
        # Create the fake photon PDF
        self.h_fakephotongjet = self.file.Get("fakephotongjet_histo")
        self.f_fakephotonPDF = self.file.Get("fakephotonPDF_fit")
    
    def Plot(self, square:bool, iPos:int,
             x_range:list, y_range:list, r_range:list,
             x_axis_title:str, y_axis_title:str, ratio_title:str,
             plot_type:str, id_type:str, draw_sig:bool, data_driven:bool)->None:
        CMS.SetExtraText("Preliminary")
        
        if id_type == 'max' or id_type == 'maxphoid':
            sample_name = 'maxphoid'
        else:
            sample_name = 'minphoid'
        if data_driven:
            if plot_type == "pdf":
                canvas_name = f"{sample_name}_pos{iPos}.pdf"
            else:
                canvas_name = f"{sample_name}_pos{iPos}.png"
        else:
            if plot_type == "pdf":
                canvas_name = f"{sample_name}_origin_pos{iPos}.pdf"
            else:
                canvas_name = f"{sample_name}_origin_pos{iPos}.png"
        
        # Remove .pdf or .png in "canvas_name"
        _canvas_name = canvas_name.split(".")[0]
        
        CMS.SetLumi(138)
        CMS.SetEnergy("13")
        
        dicanv = CMS.cmsDiCanvas(
            _canvas_name,
            x_range[0], x_range[1], # X-axis range: xmin, xmax
            y_range[0], y_range[1], # Y-axis range: ymin, ymax
            r_range[0], r_range[1], # Ratio range: rmin, rmax
            x_axis_title, # X-axis title
            y_axis_title, # Y-axis title
            ratio_title, # Ratio title
            square = square,
            extraSpace = 0.1,
            iPos = iPos
        )
        
        dicanv.cd(1)
        dicanv.cd(1).SetLogy()
        leg = CMS.cmsLeg(0.45, 0.89-0.05*5, 0.89, 0.89, textSize=0.04, columns=2)
        leg.AddEntry(self.h_data, "Data", "lp")
        
        if data_driven:
            bkg_dict = {
                "VV + V#gamma": self.h_diboson,
                "top quark(s)": self.h_top,
                "Drell-Yan": self.h_DY,
                'ggh': self.h_ggh,
                'tth': self.h_tth,
                'vbf': self.h_vbf,
                "diphoton": self.h_diphoton,
                "(#gamma) + jets": self.h_gjet
            }
        else:
            bkg_dict = {
                "VV + V#gamma": self.h_origdiphoton,
                "top quark(s)": self.h_top,
                "Drell-Yan": self.h_DY,
                'ggh': self.h_ggh,
                'tth': self.h_tth,
                'vbf': self.h_vbf,
                "diphoton": self.h_diphoton,
                "(#gamma) + jets": self.h_origgjet
            }
        bkg_palette = ['#d8955f', '#b0eff6', '#5b2494', '#eebdf3', '#ee9de7', '#f079d5', '#0e6b84', '#86afd5']
        
        stack = ROOT.THStack("stack", "Stacked")
        CMS.cmsDrawStack(stack, leg, bkg_dict, palette=bkg_palette)
        CMS.cmsDraw(self.h_data, "P", mcolor=ROOT.kBlack)
        
        CMS.fixOverlay()
        
        ROOT.TGaxis.SetExponentOffset(-0.1, 0.01, "Y")
        
        if draw_sig:
            style_zh = {"style":"hist", "lcolor": ROOT.kRed, "lwidth":2, "fstyle":0}
            style_wh = {"style":"hist", "lcolor": ROOT.kRed+2, "lwidth":2, "fstyle":0}
            leg.AddEntry(self.h_zh, "f_{g1}=1 ZH#times500", "f")
            leg.AddEntry(self.h_wh, "f_{g1}=1 WH#times500", "f")
            CMS.cmsDraw(self.h_zh, **style_zh)
            CMS.cmsDraw(self.h_wh, **style_wh)
        
        dicanv.cd(2)
        if data_driven:
            CMS.cmsDraw(self.h_ratio, "P", mcolor=ROOT.kBlack)
        else:
            CMS.cmsDraw(self.h_ratio_origin, "P", mcolor=ROOT.kBlack)
        
        ref_line_u = ROOT.TLine(x_range[0], 1.5, x_range[1], 1.5)
        ref_line = ROOT.TLine(x_range[0], 1, x_range[1], 1)
        ref_line_d = ROOT.TLine(x_range[0], 0.5, x_range[1], 0.5)
        
        CMS.cmsDrawLine(ref_line_u, lcolor=ROOT.kBlack, lstyle=ROOT.kDotted)
        CMS.cmsDrawLine(ref_line, lcolor=ROOT.kBlack, lstyle=ROOT.kDotted)
        CMS.cmsDrawLine(ref_line_d, lcolor=ROOT.kBlack, lstyle=ROOT.kDotted)
        
        CMS.SaveCanvas(dicanv, canvas_name)
    
    def Plot_pdf(self, square:bool, iPos:int):
        '''
        Take TH1 "fakephotongjet_hist" and TF1 "fakephotonPDF_fit" from the input file
        and plot them in a canvas.
        '''
        CMS.SetExtraText("Simulation")
        canv_name = 'FakephotonPDF_gjet_runII.pdf'
        CMS.SetLumi("138")
        CMS.SetEnergy("13")
        CMS.ResetAdditionalInfo()
        CMS.AppendAdditionalInfo("#gamma + jets")   
        canv = CMS.cmsCanvas(
            canv_name,
            -0.9, 1.1, # X-axis range: xmin, xmax
            0, 0.16, # Y-axis range: ymin, ymax
            "Fake photon ID", # X-axis title
            " ", # Y-axis title  
            square = CMS.kSquare,
            extraSpace = 0.01,
            iPos = iPos
        )
        # leg = CMS.cmsLeg(0.45, 0.89-0.05*2, 0.89, 0.89, textSize=0.04)  
         
        canv.cd()
        # Draw the fake photon histogram
        CMS.cmsDraw(self.h_fakephotongjet, "P", mcolor=ROOT.kBlue+2, lcolor=ROOT.kRed+2, lwidth=2)
        
        CMS.fixOverlay()
        
        CMS.SaveCanvas(canv, canv_name)

def main(self, square:bool, iPos:int,
         x_range:list, y_range:list, r_range:list,
         x_axis_title:str, y_axis_title:str, ratio_title:str,
         plot_type:str, id_type:str, draw_sig:bool, data_driven:bool=True)->None:
    plotter = Plotter(self, id_type)
    plotter.Plot(square, iPos, x_range, y_range, r_range, x_axis_title, y_axis_title, ratio_title, plot_type, id_type, draw_sig, data_driven)
    plotter.Plot_pdf(square, iPos)

if __name__ == "__main__":
    y_range = [2e-1, 2e9]
    r_range = [0., 2.]
    ratio_title = "Data/MC"
    plot_type = ["pdf", "png"]
    
    inputfile = "phid_file.root"
    x_range = [-0.7, 1]
    x_axis_title_max = "Max photon ID"
    x_axis_title_min = "Min photon ID"
    y_axis_title = "Events/0.06"
    
    for plot_type in plot_type:
        main(inputfile, True, 0, x_range, y_range, r_range, x_axis_title_max, y_axis_title, ratio_title, plot_type, "max", True, True)
        main(inputfile, True, 0, x_range, y_range, r_range, x_axis_title_max, y_axis_title, ratio_title, plot_type, "max", True, False)
        main(inputfile, True, 0, x_range, y_range, r_range, x_axis_title_min, y_axis_title, ratio_title, plot_type, "min", True, True)
        main(inputfile, True, 0, x_range, y_range, r_range, x_axis_title_min, y_axis_title, ratio_title, plot_type, "min", True, False)