"""Silent 25 Hz planar replays of the simulated nodes, with a moving force cursor."""
import json

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from matplotlib.font_manager import findfont

from ..validation.compare import filter_cell
from .compare import REFERENCE, read
from .model import OUT, RUNS

INK,TEAL,GOLD,RED,GREY = '#142f43','#007e82','#c97614','#be3844','#70869b'
WIDTH,HEIGHT = 900,442
S = 2
FONT = {n:ImageFont.truetype(findfont('DejaVu Sans'),S*n) for n in (12,13,15,18,20)}


def movie(name,title):
    with np.load(RUNS/f'{name}.npz') as f:
        frames,nodes,ring = f['frames'],f['nodes'],int(f['ring'])
        report = json.loads(str(f['meta']))[0]
        cell = filter_cell(f['cell_A_N'])
        foot,leash = f['foot_N'],f['leash_N']
        work = f['muscle_work_J']
    spec = report['spec']
    release,end = spec['release'],spec['seconds']
    canvas = Image.new('RGB',(WIDTH*S,HEIGHT*S),'white')
    d = ImageDraw.Draw(canvas)

    def label(x,y,s,color=INK,size=13):
        d.text((S*x,S*y),s,font=FONT[size],fill=color,anchor='lm')

    def line(points,color,width=1):
        d.line([(S*x,S*y) for x,y in points],fill=color,width=round(S*width))

    def dot(x,y,r,color):
        d.ellipse((S*(x-r),S*(y-r),S*(x+r),S*(y+r)),fill=color)

    def clock(t):
        return 50+800*t/end

    label(22,21,title,size=18)
    label(22,46,'50 m fixed span   /   74 kg   /   conditional rubber curve   /   vertical plane',GREY)
    for z in (0,-5,-10):
        y = 99-16*z
        label(8,y,str(z),GREY,12)
        line([(44,y),(856,y)],'#e4ebf0')
    label(8,76,'m',GREY,12)
    for x in (50,850):
        line([(x,89),(x,110)],INK,5)
    label(50,280,'Main & centre',TEAL)
    label(184,280,'Backup',GREY)
    label(274,280,'Bungees',GOLD)
    label(381,280,'Ring / walker',INK)
    label(519,280,'Foot load',TEAL)
    label(635,280,'Taut leash',RED)
    label(50,308,'Anchor A   /   kN',INK,15)
    label(254,308,'Simulated, 41 ms',TEAL)
    for k in (1,2,3,4):
        label(24,422-23*k,str(k),GREY,12)
        line([(50,422-23*k),(850,422-23*k)],'#e4ebf0')
    for t in range(0,int(end)+1,5):
        label(clock(t)-4,421,f'{t} s',GREY,12)
    if name!= 'recontact':
        origin = next(float(x['origin_s']) for x in read(OUT/'forecasts.csv') if x['case']==name)
        obs = [(clock(float(x['time_s'])+origin),422-.023*float(x['measured_N']))
               for x in read(OUT/'histories.csv') if x['event']==name.split('_')[0]]
        line(obs,GREY,2)
        label(420,308,'LineScale',GREY)
    line([(clock((i+.5)*.001),422-.023*cell[i]) for i in range(0,len(cell),10)],TEAL,1.5)
    line([(clock(release),323),(clock(release),404)],GOLD,1.5)
    label(642,308,f'Slip at {release:.2f} s',GOLD)
    palette = canvas.resize((WIDTH,HEIGHT)).quantize(96)
    colors = palette.getpalette()[:96*3]
    for color in (RED,TEAL,INK,GOLD,GREY):
        colors += list(bytes.fromhex(color[1:]))
    palette.putpalette(colors)

    def render():
        nonlocal d
        for i,q in enumerate(frames):
            t,j = i*.04,max(0,40*i-1)
            img = canvas.copy()
            d = ImageDraw.Draw(img)
            xy = q*[16,-16]+[50,99]
            for k in (4,8,3,5,7,0,9):
                color = GREY if k in (4,8) else GOLD if k in (0,9) else TEAL
                line(xy[nodes[k]],color,2 if k not in (0,9) else 4)
            x,y = xy[-1]
            if leash[j]>0:
                line([(x,y+.8),xy[ring]],RED,3)
            if foot[j]>0:
                line([(x,y),xy[ring]],TEAL,4)
            dot(*xy[ring],4,INK)
            dot(x,y,6,INK)
            dot(x,y,3,'white')
            stage = ('Pumping' if foot[j]>0 else 'Feet clear') if t<release else (
                'Flight' if t<report['engagement_s'] else 'Arrest' if t<release+3 else 'Passive decay')
            label(615,20,stage,INK,18)
            label(782,20,f'{t:5.2f} s',INK,18)
            label(602,46,f'Active work {work[j]:.0f} J   /   cell {cell[j]/1000:.2f} kN')
            label(52,70,f'Foot {foot[j]:.0f} N',TEAL)
            label(182,70,f'Leash {leash[j]:.0f} N',RED)
            line([(clock(t),323),(clock(t),404)],INK)
            dot(clock(t),422-.023*cell[j],4,INK)
            yield img.resize((WIDTH,HEIGHT),Image.Resampling.LANCZOS).quantize(
                palette=palette,dither=Image.Dither.NONE)
    frames_out = render()
    next(frames_out).save(OUT/(name+'.gif'),save_all=True,append_images=frames_out,
                          loop=0,duration=40,optimize=True,disposal=1)


if __name__=='__main__':
    movie(REFERENCE,'B475   /   Slip during ascent')
    movie('C861_scaled_upper','C861   /   Slip at the upper turn')
    movie('recontact','Repeated takeoff and landing   /   High stroke trial')
