// Shared geometry for the 480 × 320 diagram drawings. Keep major strokes
// visible at thumbnail size. Explanations and units belong in the linked text.
export const ink='#f5efdd', jade='#7edcbd', gold='#ffbd67', base='#101310';
export const pale='#1a2824', pine='#22574c', ochre='#69482a', rule='#638277';
export const hatch='url(#hatch)', warm='url(#warm)';
export const many=(n,draw)=>Array.from({length:n},(_,i)=>draw(i)).join('');
export const group=(transform,svg)=>`<g transform="${transform}">${svg}</g>`;
export const at=(x,y,svg)=>group(`translate(${x} ${y})`,svg);
export const rotate=(degrees,x,y,svg)=>group(`rotate(${degrees} ${x} ${y})`,svg);
const paint=(color,width,fill,dash)=>`stroke="${color}" stroke-width="${width}" fill="${fill}"${dash?' stroke-dasharray="'+dash+'"':''}`;
export const path=(d,color=ink,width=4,fill='none',dash='')=>
  `<path d="${d}" ${paint(color,width,fill,dash)}/>`;
export const line=(x,y,a,b,color=ink,width=4,dash='')=>
  path(`M${x} ${y}L${a} ${b}`,color,width,'none',dash);
export const box=(x,y,w,h,fill=pale,color=ink,width=3,r=0)=>
  `<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${r}" ${paint(color,width,fill)}/>`;
export const oval=(x,y,rx,ry,color=ink,width=3,fill='none',dash='',cap='round')=>
  `<ellipse stroke-linecap="${cap}" cx="${x}" cy="${y}" rx="${rx}" ry="${ry}" ${paint(color,width,fill,dash)}/>`;
export const dot=(x,y,r=7,fill=gold,color=base,width=2.5)=>oval(x,y,r,r,color,width,fill);
export const poly=(pts,...style)=>path('M'+pts.join(' L'),...style);
export const sample=(n,point)=>Array.from({length:n+1},(_,i)=>point(i/n,i));

export function arrow(x,y,a,b,color=gold,width=5,size=17) {
  const dx=a-x, dy=b-y, length=Math.hypot(dx,dy);
  return line(x,y,a-dx*size*.7/length,b-dy*size*.7/length,color,width)+
    at(a,b,rotate(Math.atan2(dy,dx)*180/Math.PI,0,0,
      path(`M0 0 L-${size} ${size*.5}v-${size}Z`,color,1,color)));
}

export function grid(x,y,w,h,cols,rows) {
  return many(cols+1,i=>line(x+i*w/cols,y,x+i*w/cols,y+h,'#335046',2))+
    many(rows+1,i=>line(x,y+i*h/rows,x+w,y+i*h/rows,'#335046',2));
}

export const cells=(x,y,cols,rows,step,draw)=>
  many(rows,r=>many(cols,c=>draw(x+c*step,y+r*step,c,r)));

function stripes(id,color) {
  return `<pattern id="${id}" patternUnits="userSpaceOnUse" width="12" height="12">
    <path d="M-1 1L1 -1M-1 13L13 -1M11 13L13 11" stroke="${color}" stroke-width="2.5"/>
  </pattern>`;
}

export function diagram(body) {
  return `<svg xmlns="http://www.w3.org/2000/svg" width="960" height="640" viewBox="0 0 480 320">
    <defs>${stripes('hatch',rule)}${stripes('warm',gold)}</defs>
    <rect width="480" height="320" fill="#101310"/>
    <g stroke-linecap="round" stroke-linejoin="round">${body}</g>
  </svg>`;
}
