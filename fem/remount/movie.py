"""Orthographic node histories and force schematics, no inferred limb motion."""
import numpy as np
from PIL import Image, ImageDraw, ImageFont

from .compare import load
from .model import OUT, RUNS

INK,MAIN,BACK,RUBBER,BODY,HAND,SEAT,LEASH = (
    '#142942','#1763a5','#8894b0','#148372','#a6356a','#d66510','#00816d','#7045b0')
PALE = '#edf2f7'
FONT = ImageFont.truetype('DejaVuSans.ttf',15)
BOLD = ImageFont.truetype('DejaVuSans-Bold.ttf',18)


def dot(d,x,y,c,r=5):
    d.ellipse((x-r,y-r,x+r,y+r),fill=c,outline='white',width=1)


def history(name):
    with np.load(RUNS/f'{name}.npz') as f:
        return (*load(name),f['frames'],f['nodes'],int(f['ring']))


def film(name,frames,ms):
    images = [im.convert('P',palette=Image.Palette.ADAPTIVE,colors=96) for im in frames]
    images[0].save(OUT/name,save_all=True,append_images=images[1:],loop=0,duration=ms)


def comparison():
    runs = [history(k+'0') for k in 'ABC']
    for i in range(980,1471,3):
        im = Image.new('RGB',(960,628),PALE)
        d = ImageDraw.Draw(im)
        d.text((24,14),'50 m span    /    regular tapes    /    elevation',INK,font=BOLD)
        d.text((925,15),f'{i*.02-20.4:+.2f} s from slip',INK,font=BOLD,anchor='ra')
        for j,(r,h,y,frames,nodes,ring) in enumerate(runs):
            top = 50+184*j
            d.rounded_rectangle((14,top,946,top+176),10,'white')
            d.text((31,top+8),['A   Hanging','B   First rebound','C   Second rebound'][j],INK,font=BOLD)
            k = i*10-1
            state = 'Foot' if h['foot_N'][k] else 'Flight'
            for key,label in [('leash','Leash'),('hand','Grip'),('seat','Seat')]:
                if abs(h[key+'_N'][k])>.1:
                    state = label
            d.text((465,top+10),state,INK,font=FONT,anchor='ma')
            d.text((919,top+10),f'A cell    {y[20*i]*.001:.2f} kN',INK,font=FONT,anchor='ra')
            q = frames[i]
            xy = np.array([480,top+34])+(q[:,[0,2]]-[25,0])*[15,-15]
            d.line((105,top+34,855,top+34),PALE,1)
            for path in (4,8,3,7,5,0,9):
                color = BACK if path in (4,8) else RUBBER if path in (0,9) else MAIN
                d.line(list(map(tuple,xy[nodes[path]])),color,3 if color!=RUBBER else 6)
            d.line(list(map(tuple,xy[[ring,-1]])),LEASH if state=='Leash' else INK,2)
            dot(d,*xy[ring],INK)
            dot(d,*xy[-1],BODY,6)
        d.text((27,605),'Blue   main      Grey   backup      Green   bungees      Black   ring      Berry   walker COM',INK,font=FONT)
        yield im


def detail():
    r,h,y,frames,nodes,ring = history('B11')
    for i in range(1080,1271):
        im = Image.new('RGB',(860,485),PALE)
        d = ImageDraw.Draw(im)
        t,k = i*.02,i*10-1
        d.text((24,15),'First rebound    /    seed 11    /    moving ring frame',INK,font=BOLD)
        d.text((836,15),f'{t-20.4:+.2f} s from slip',INK,font=BOLD,anchor='ra')
        d.rounded_rectangle((16,55,462,469),10,'white')
        d.rounded_rectangle((478,55,844,469),10,'white')
        q = frames[i]
        xy = (q[:,[0,2]]-q[ring,[0,2]])*[165,-165]+[240,174]
        pts = xy[nodes[5]]
        d.line(list(map(tuple,pts[(pts[:,0]>25)&(pts[:,0]<452)])),MAIN,4)
        x,z = xy[-1]
        d.text((35,71),'Centre web  /  actual nodal profile',INK,font=FONT)
        if r['seated']<=t:
            d.line((177,134,303,134),SEAT,2)
            d.text((38,126),'Seat threshold',SEAT,font=FONT)
        if h['leash_N'][k]>0:
            d.line((240,174,x,z+8),LEASH,4)
        if r['grab']<=t<r['grab']+1.22*r['duration']:
            d.line((x,z,277,z,277,174,240,174),HAND,4)
            dot(d,277,174,HAND,7)
        if h['seat_N'][k]>0:
            d.line((x,z,206,z,206,174,240,174),SEAT,5)
        dot(d,240,174,INK,7)
        dot(d,x,z,BODY,10)
        dot(d,x,z+8,LEASH,4)
        d.text((35,437),'COM and harness  /  offset force paths',INK,font=FONT)
        for j,(key,c) in enumerate([('leash',LEASH),('hand',HAND),('seat',SEAT)]):
            value = h[key+'_N'][k]
            pos = 79+64*j
            d.text((500,pos),key.capitalize(),c,font=BOLD)
            d.text((820,pos),f'{value: .0f} N',INK,font=BOLD,anchor='ra')
            d.line((500,pos+35,820,pos+35),PALE,10)
            d.line((530,pos+35,530+.14*value,pos+35),c,10)
        d.text((500,286),'Relative height and speed',INK,font=BOLD)
        d.text((500,320),f"{h['com_z_m'][k]-h['ring_z_m'][k]:+.3f} m      "
                           f"{h['com_v_m_s'][k]-h['ring_v_m_s'][k]:+.2f} m/s",INK,font=FONT)
        d.text((500,367),'Signed arm work',INK,font=BOLD)
        d.text((500,401),f"{h['pull'][k]:.0f} J      grip loss   {h['grip'][k]:.0f} J",INK,font=FONT)
        yield im


if __name__=='__main__':
    film('branches.gif',comparison(),60)
    film('transfer.gif',detail(),60)
