from manim import *
import math

class JSF(Scene):
    def construct(self):
        title = Text("Joint Selectivity Fold", font_size=44).to_edge(UP)
        self.play(Write(title))
        values = [8.90, 8.90, 6.06]
        chart = BarChart(values, bar_names=["CDK2", "CDK4", "CDK6"], y_range=[0,10,2], x_length=7, y_length=3, bar_colors=[TEAL,TEAL,ORANGE]).shift(DOWN*0.2)
        labels = chart.get_bar_labels()
        note = Text("Illustrative predicted pIC50 values", font_size=24).to_edge(DOWN)
        self.play(Create(chart), Write(labels), FadeIn(note))
        self.wait(3)
        self.play(FadeOut(chart),FadeOut(labels),FadeOut(note))
        eq = MathTex(r"JSF=10^{\min(pIC_{50}^{CDK2},pIC_{50}^{CDK4})-pIC_{50}^{CDK6}}").scale(0.85)
        self.play(Write(eq))
        self.wait(3)
        calc = MathTex(r"10^{\min(8.90,8.90)-6.06}",r"\approx",f"{10**(min(values[:2])-values[2]):.2f}")
        self.play(TransformMatchingTex(eq,calc))
        self.wait(3)
        caption = Text("Predicted biochemical selectivity; not clinical safety",font_size=24).to_edge(DOWN)
        self.play(FadeIn(caption))
        self.wait(4)
