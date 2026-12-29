import {ink,jade,gold,base,pine,pale,ochre,rule,hatch,many,at,rotate,
  path,line,box,oval,dot,arrow,cells,grid,poly,sample} from './plates.mjs';

function valley() {
  // Quadratic bowl with distinct horizontal and vertical curvature.
  const steps=sample(12,(_,i)=>[259-157*.81**i,160-93*(-.8)**i]);
  return rotate(-11,240,160,
    many(6,i=>oval(259,160,30+i*34,12+i*16,i===5?jade:rule,2.7))+
    poly(steps,gold,4)+steps.map(([x,y])=>dot(x,y,6)).join('')+dot(259,160,7,jade));
}

function decay() {
  const step=(x,sx,sy)=>at(x,162,
    grid(-80,-100,160,200,4,5)+oval(0,0,88,113,ink,3)+
    line(-95,0,95,0,rule,2)+line(0,-120,0,120,rule,2)+
    oval(0,0,sx*88,sy*113,jade,4,pine)+
    many(8,i=>{
      const a=i*Math.PI/4,X=88*Math.cos(a),Y=113*Math.sin(a);
      return arrow(X,Y,sx*X,sy*Y,gold,3,11);
    }));
  return step(128,.38,.79)+step(353,.62,.62);
}

function sign() {
  return grid(56,48,368,224,8,4)+
    path('M45 160H436M240 33V284',ink,3)+
    path('M56 251H240M240 69H424',jade,8)+
    many(2,i=>dot(240,69+i*182,10,base,jade,4))+
    line(240,251,240,69,rule,3,'5 9')+dot(240,160,9,gold)+
    [95,163,284,390].map(x=>arrow(x,160,x,x<240?245:75,gold,4)).join('');
}

function curvature() {
  // The tangents coincide after translation. The two parabolas have different minima.
  const quadratic=(origin,k)=>at(origin,0,
    grid(-92,52,184,222,4,4)+line(-99,274,99,274,ink,3)+
    poly(sample(96,t=>{const x=(2*t-1)*Math.sqrt(190/k);return [x,245-k*x*x];}),jade,5)+
    line(-30,245+1/(4*k)+30,88,245+1/(4*k)-88,gold,4)+
    dot(1/(2*k),245-1/(4*k),9)+dot(0,245,6,jade));
  return quadratic(125,.022)+quadratic(355,.084);
}

function polar() {
  const lattice=(x,w,h)=>at(x,158,rotate(-28,0,0,
    oval(0,0,w,h,jade,4,pale)+
    many(12,i=>{
      const angle=i*Math.PI/6;
      const a=w*Math.cos(angle),b=h*Math.sin(angle);
      return line(0,0,a,b,rule,2)+dot(a,b,4,jade,'none');
    })+arrow(0,0,w,0,gold,5)+arrow(0,0,0,-h,ink,5)+dot(0,0,6,ink)));
  return lattice(126,116,47)+arrow(236,158,269,158,jade,4,13)+lattice(367,87,87);
}

function equalBudget() {
  return grid(56,48,375,224,6,4)+path('M56 36V272H442',ink,4)+
    many(3,i=>{
      const track=sample(75,t=>[56+375*t,255-i*35-(178-i*35)*Math.exp(-t*[2,4,10][i])]);
      const color=[jade,ink,gold][i];
      return poly(track,color,5,'none',['','9 7',''][i])+dot(...track[40],9,color);
    })+line(256,36,256,271,rule,3,'5 9');
}

function locality() {
  const layout=(x,horizontal)=>cells(x,70,8,8,23,(x,y,c,r)=>{
    const hot=horizontal?r===2:c===2;
    return box(x,y,18,18,hot?gold:pale,hot?gold:rule,2);
  });
  return layout(38,false)+layout(263,true)+
    arrow(93,30,93,59)+arrow(226,125,254,125)+
    many(8,i=>dot(47+23*i,274,5,i===2?gold:rule,'none'))+
    line(274,274,431,274,gold,7);
}

function spectrum() {
  const wave=t=>[51+t*378,89-52*Math.sin(2*Math.PI*t)];
  return grid(51,37,378,104,8,2)+poly(sample(100,wave),jade,4)+
    many(8,i=>{const [x,y]=wave(i/8);return line(x,89,x,y,ink,3)+dot(x,y,7,jade);})+
    arrow(240,151,240,184,ink,3,13)+line(41,274,434,274,ink,3)+
    many(8,i=>{
      const x=51+i*378/8,h=i===1||i===7?82:0;
      return line(x,274,x,274-h,gold,6)+dot(x,274-h,8,h?gold:rule);
    });
}

function feasible() {
  const target=[81+312*.8,267-222*.6],points=[[81,267]];
  for(let i=0;i<5;i++) {
    const [x,y]=points.at(-1);
    const [a,b]=(target[0]-x)/312>(y-target[1])/222?[393,267]:[81,45];
    // Optimise on the chord in simplex coordinates.
    const dx=(a-x)/312,dy=(b-y)/222;
    const step=(dx*(target[0]-x)/312+dy*(target[1]-y)/222)/(dx**2+dy**2);
    points.push([x+step*(a-x),y+step*(b-y)]);
  }
  return path('M81 45V267H393Z',jade,4,pine)+
    many(4,i=>oval(...target,38+i*28,(38+i*28)*222/312,rule,2,'none','6 7'))+
    dot(...target,10,ink)+poly(points,gold,5)+
    points.map(p=>dot(...p,7)).join('');
}

function symmetric() {
  return cells(54,33,4,4,48,(x,y,c,r)=>{
    const hot=c+r===3&&c*r===2;
    return box(x,y,42,42,hot?gold:c>r?hatch:pine,hot?gold:c>r?rule:jade,3);
  })+line(48,27,246,225,ink,3,'5 7')+
    path('M171 102H258V226M123 150V226H258V244',gold,3,'none','6 6')+
    cells(48,247,10,1,39,(x,y,c)=>box(x,y,34,34,c===5?gold:pine,c===5?gold:jade,3))+
    path('M345 75l49 49M394 75l-49 49M351 75h-6v6M388 75h6v6M388 124h6v-6M345 118v6h6',ink,4);
}

function band() {
  const tile=(x,y,k)=>box(x,y,29,29,k===0?gold:Math.abs(k)===1?pine:base,
    k===0?gold:Math.abs(k)===1?jade:rule,2.5);
  return cells(29,62,6,6,33,(x,y,c,r)=>tile(x,y,r-c))+
    arrow(232,160,259,160,ink,4,12)+
    cells(270,116,6,3,31,(x,y,c,r)=>
      c+r===0||c+r===7?box(x,y,29,29,hatch,rule):tile(x,y,r-1));
}

function descent() {
  const contour=(t,s)=>[249+s*(157*Math.cos(t)+37*Math.sin(2*t)),160+s*(92*Math.sin(t)-27*Math.cos(2*t))];
  const track=[[82,160],[152,92],[287,115],[302,189],[214,189],[206,153],[252,140],[249,160]];
  return rotate(-17,240,160,many(8,i=>poly(sample(110,t=>contour(2*Math.PI*t,.2+i*.125)),
    i%2?jade:rule,2.4))+poly(track,gold,5)+track.map(p=>dot(...p,6)).join(''));
}

function cycloid() {
  const x=51,r=60,a=2*Math.PI*.65,cy=195;
  const point=t=>[x+r*(t-Math.sin(t)),cy+r*Math.cos(t)];
  return many(3,i=>oval(x+r*(i+1)*Math.PI/2,cy,r,r,rule,2,'none','7 7'))+
    line(28,255,452,255,ink,4)+oval(x+r*a,cy,r,r,jade,4,pine)+
    poly(sample(100,t=>point(t*2*Math.PI)),gold,6)+
    line(x+r*a,cy,...point(a),ink,4)+dot(x+r*a,cy,7,ink)+dot(...point(a),11)+
    arrow(93,73,364,73,ink,3);
}

export const math={
  'optimizers-01-gradient-and-momentum':valley,
  'optimizers-02-adaptive-steps':decay,
  'optimizers-03-lion':sign,
  'optimizers-04-sophia':curvature,
  'optimizers-05-matrix-geometry':polar,
  'optimizers-06-comparing-training-runs':equalBudget,
  'matrix-multiplication':locality,
  'fast-matrix-vector-products':spectrum,
  'frank-wolfe-algorithm':feasible,
  'symmetric-storage-gaxpy':symmetric,
  'band-storage-gaxpy':band,
  'series-optimizer-methods':descent,
  'daily-math':cycloid,
};
