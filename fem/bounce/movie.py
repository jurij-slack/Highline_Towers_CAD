"""Equal-scale elevation plus following detail, both in the AB plane."""
import argparse
import subprocess
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from ..fall.movie import BACK, END, INK, LEASH, MAIN, RULE, S, SOFT, Elevation, Panel
from .model import OUT, settings


class View(Elevation):
    def __init__(self, folder):
        super().__init__(folder)
        s = settings(folder/"summary.json")
        self.off = s["takeoff"]["time_s"]
        self.catch = next(e["time_s"] for e in s["events"] if e["kind"]=="engage")
        with np.load(folder/"history.npz") as h:
            self.foot = h["foot_N"]/1000
            self.force = [self.foot,self.leash,h["cell_A_N"]/1000,h["cell_B_N"]/1000]
        self.scale = 1250/self.p[0,-2,0]

    def rig(self,p,i,scale,origin):
        def xy(r):
            return origin+r*[scale,-scale]

        q,c = self.p[i],self.c
        for key,ids in self.lines.items():
            if key.endswith(("internal","external")) or key=="centre_backup":
                continue
            color,w = {"rubber":(END,6),"main":(MAIN,3),"backup":(BACK,2)}[key.split("_")[-1]]
            p.line([xy(r) for r in q[ids]],color,w)
        body,ring = q[-1],q[self.ring]
        harness = body+[0.,c["harness_m"]-c["com_m"]]
        d = ring-harness
        normal = np.array([d[1],-d[0]])/max(np.linalg.norm(d),1e-12)
        bend = (ring+harness)/2+normal*np.sign(normal[0])*.5*np.sqrt(max(0,c["leash_m"]**2-d@d))
        p.line([xy(harness),xy(bend),xy(ring)],LEASH,3)
        # Schematic two-link legs. The projected foot tracks the vertical contact.
        u = np.clip((self.time[i]-c["push"])/c["rise"],0,1)
        reach = c["leg_start"]+c["stroke"]*u*u*(3-2*u)
        if self.time[i]<self.off:
            reach = min(reach,body[1]-ring[1])
        else:
            reach += (c["com_m"]-reach)*min(1,(self.time[i]-self.off)/.12)
        hip = body-[0,.07]
        knee = np.sqrt(max(0,.485**2-((reach-.07)*.5)**2))
        def limb(points,w):
            p.line([xy(r) for r in points],INK,max(2,w*scale))
        limb([hip,body+[0,.49]],.13)
        for side in (-1,1):
            limb([hip,hip+[side*knee,(.07-reach)*.5],body+[0,-reach],
                  body+[side*.1,-reach]],.056)
            limb([body+[0,.39],body+[side*.23,.21],body+[side*.32,.02]],.05)
        p.dot(xy(body+[0,.63]),max(3,.12*scale),INK)
        p.dot(xy(harness),max(3,.035*scale),LEASH)
        p.dot(xy(ring),max(4,.05*scale),MAIN,False)

    def layout(self,start,stop,slow):
        p = Panel(1440,900)
        p.label(42,42,"FEM 3.1b    /    FreestyleV1",27,INK,True)
        p.label(467,42,f"72 kg    ·    Entry {self.c['incoming']:.2f} m/s down    ·    Rigid heads",20,SOFT)
        p.label(1390,42,"Real time" if slow==1 else f"Slow motion   × {slow}",21,MAIN,True,"rm")
        p.line([(40,78),(1400,78)],RULE)
        for side,xz,base in zip("AB",self.p[0,-3:-1],self.base):
            x,y = [95,201]+xz*[self.scale,-self.scale]
            bx,by = [95,201]+base*[self.scale,-self.scale]
            p.label(x,y-26,side,21,INK,True,"mm")
            for dx in (-6,6):
                p.line([(x+dx,y),(bx+dx,by)],SOFT)
            p.line(list(zip(np.linspace(x,bx,25)+6*(-1.)**np.arange(25),np.linspace(y,by,25))),SOFT,1)
            p.line([(bx-18,by),(bx+18,by)],INK,4)
        p.line([(40,535),(1400,535)],RULE)
        p.label(519,572,"Forces  /  kN",21,INK,True)
        p.label(1388,572,"Time since entry  /  s",18,SOFT,False,"rm")
        mask = (self.time>=start)&(self.time<=stop)
        for row,(label,color) in enumerate(zip(("Foot","Leash","Cell A","Cell B"),(END,LEASH,MAIN,BACK))):
            y = 650+row*65
            p.label(520,y-22,label,19,color,True)
            p.line([(709,y),(1388,y)],RULE)
            p.line(list(zip(709+679*(self.time[mask]-start)/(stop-start),
                            y-10*self.force[row][mask])),color,1.5)
        for t in np.linspace(start,stop,5):
            p.label(709+679*(t-start)/(stop-start),871,f"{t:.2f}",16,SOFT,False,"mm")
        return p

    def frame(self,template,i,start,stop):
        p = Panel(1,1)
        p.image = template.image.copy()
        p.draw = ImageDraw.Draw(p.image)
        self.rig(p,i,self.scale,np.array([95.,201.]))
        detail = Panel(445,315,"#edf3f3")
        self.rig(detail,i,101,[224,151]+self.p[i,-1]*[-101,101])
        detail.draw.rectangle((0,274*S,445*S,315*S),fill="#edf3f3")
        detail.label(15,21,"COM frame",16,SOFT,True)
        detail.label(15,292,f"{self.speed[i]:+.2f} m/s",18,INK,True)
        detail.line([(317,292),(367.5,292)],INK)
        detail.label(375,292,"0.5 m",16)
        p.image.paste(detail.image,(40*S,555*S))
        t = self.time[i]
        phase = ("Foot loaded" if self.foot[i]>0 else "Approach") if t<self.off else (
            "Leash taut" if self.leash[i]>0 else "Free flight")
        p.label(62,115,f"{t:.3f} s     {phase}",21,INK,True)
        x = 709+679*(t-start)/(stop-start)
        p.line([(x,595),(x,845)],INK,1)
        for row,values in enumerate(self.force):
            p.label(664,628+65*row,f"{values[i]:.2f}",21,INK,True,"rm")
            p.dot((x,650+65*row-10*values[i]),4,INK)
        return p.image.resize((1440,900),Image.Resampling.BILINEAR)

    def render(self,path,ffmpeg,slow=1):
        start,stop = (0,self.time[-1]) if slow==1 else (self.off-.12,self.catch+.18)
        p = self.layout(start,stop,slow)
        cmd = [ffmpeg,"-y","-loglevel","error","-f","rawvideo","-s","1440x900",
               "-pix_fmt","rgb24","-r","50","-i","-","-c:v","libx264","-threads","3",
               "-preset","fast","-crf","17","-pix_fmt","yuv420p","-movflags","+faststart",str(path)]
        with subprocess.Popen(cmd,stdin=subprocess.PIPE) as encoder:
            for t in np.linspace(start,stop,round((stop-start)*slow*50)+1):
                frame = self.frame(p,round(t/self.time[1]),start,stop)
                encoder.stdin.write(frame.tobytes())
            encoder.stdin.close()
            if encoder.wait():
                raise RuntimeError("Encoding failed")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=OUT)
    parser.add_argument("--ffmpeg",default="ffmpeg")
    args = parser.parse_args()
    for name in ("b150","b300"):
        dest = args.output/"runs"/name
        view = View(dest)
        view.render(dest/"bounce.mp4",args.ffmpeg)
        view.render(dest/"takeoff-catch.mp4",args.ffmpeg,16)
