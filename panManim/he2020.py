from manim import *
import numpy as np
import csv
from pathlib import Path
from he2020 import load_model

class He2020(Scene):
    def construct(self):
        self.camera.background_color = WHITE
        model = load_model("original_logistic")
        runs = [model.simulate(days=7), model.simulate(days=7,palbociclib=1)]
        colors = [BLUE_E, RED_E]
        t = runs[0]["time_h"]/24
        assert all(np.array_equal(r["time_h"],runs[0]["time_h"]) for r in runs)
        with open("he2020_trajectories.csv","w") as f:
            w=csv.writer(f)
            w.writerow(["day","control_ppRb","treated_ppRb","control_cell","treated_cell"])
            w.writerows(zip(t,runs[0]["ppRb"],runs[1]["ppRb"],runs[0]["cell"],runs[1]["cell"]))
        title=Text("He2020 | Dynamic treatment response",color=BLACK,font_size=36).to_edge(UP)
        legend=VGroup(Text("Control",color=colors[0],font_size=23),Text("Palbociclib: 1 µM",color=colors[1],font_size=23)).arrange(RIGHT,buff=.8).next_to(title,DOWN)
        self.add(title,legend)
        tracker=ValueTracker(0)
        for j,(key,label) in enumerate([("ppRb","Relative ppRb"),("cell","Relative cell population")]):
            ymax=max(1.2,max(float(np.max(r[key])) for r in runs)*1.1)
            step=float(10**np.floor(np.log10(ymax/3)))
            step*=max(1,round(ymax/3/step))
            ymax=step*np.ceil(ymax/step)
            ax=Axes(x_range=[0,7,1],y_range=[0,ymax,step],x_length=5.3,y_length=3.5,axis_config={"color":BLACK,"include_numbers":True,"font_size":19,"decimal_number_config":{"color":BLACK}},tips=False).move_to([(-3.3 if j==0 else 3.3),-.3,0])
            self.add(ax,Text(label,color=BLACK,font_size=24).next_to(ax,UP),Text("Time (days)",color=BLACK,font_size=20).next_to(ax,DOWN))
            for r,c in zip(runs,colors):
                vals=r[key]
                self.add(ax.plot_line_graph(t,vals,line_color=c,add_vertex_dots=False,stroke_width=2).set_opacity(.15))
                def curve(ax=ax,vals=vals,c=c):
                    now=tracker.get_value()
                    tt=np.r_[t[t<now],now]
                    if len(tt)<2:return Dot(ax.c2p(0,vals[0]),color=c,radius=.035)
                    return ax.plot_line_graph(tt,np.interp(tt,t,vals),line_color=c,add_vertex_dots=False,stroke_width=4)
                self.add(always_redraw(curve))
                self.add(always_redraw(lambda ax=ax,vals=vals,c=c: Dot(ax.c2p(tracker.get_value(),np.interp(tracker.get_value(),t,vals)),color=c,radius=.06)))
        self.add(Text("He et al. (2020) | Portable original logistic model | In silico, not clinical evidence",color=BLACK,font_size=19).to_edge(DOWN))
        self.play(tracker.animate.set_value(7),run_time=14,rate_func=linear)
        self.wait(3)
