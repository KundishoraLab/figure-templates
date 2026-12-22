"""Turn marker-event tables into display-ready image slots, without assigning biological labels."""
import csv
import gzip
from pathlib import Path

import numpy as np
from PIL import Image,ImageColor,ImageFilter


def event_images(path, groups, channels, radius=0):
    """Render intensity-coded point events into fixed, original-pixel grids.

    CSV columns: group,x_px,y_px,channel,intensity. Intensities are 0–255. Repeated
    events use their per-color maximum. Set radius=1 to use a three-pixel spot.
    """
    colors={c['label']:np.asarray(ImageColor.getrgb(c['color'])) for c in channels}
    if len(colors)!=len(channels) or '' in colors:
        raise ValueError('Event channels require distinct nonempty labels')
    if type(radius) is not int or not 0<=radius<=8:
        raise ValueError('Point radius must be an integer between 0 and 8')
    canvases={}
    for group,(w,h) in groups.items():
        if type(w) is not int or type(h) is not int or min(w,h)<=0 or w*h>24000000:
            raise ValueError('Supply a positive event image size of up to 24 megapixels')
        canvases[group]=np.zeros((h,w,3),dtype=np.uint8)
    fn=gzip.open if str(path).endswith('.gz') else open
    with fn(path,'rt',encoding='utf-8-sig',newline='') as f:
        for line,r in enumerate(csv.DictReader(f),2):
            if r['group'] not in canvases or r['channel'] not in colors:
                raise ValueError(f'Unrecognized group or marker at event row {line}')
            x,y,v=int(r['x_px']),int(r['y_px']),float(r['intensity'])
            a=canvases[r['group']]
            if not 0<=y<a.shape[0] or not 0<=x<a.shape[1] or not 0<=v<=255:
                raise ValueError(f'Invalid pixel coordinates or intensity at event row {line}')
            rgb=(colors[r['channel']]*(v/255)).astype('uint8')
            a[y,x]=np.maximum(a[y,x],rgb)
    return {k:(Image.fromarray(a).filter(ImageFilter.MaxFilter(2*radius+1)) if radius
               else Image.fromarray(a)) for k,a in canvases.items()}
