import {ink,jade,gold,base,pine,pale,ochre,rule,hatch,warm,many,at,rotate,
  path,line,box,oval,dot,arrow,cells,grid,poly} from './plates.mjs';

// Amounts and periods refer to the corresponding examples in reading-links.json.
// Numeric values stay in the article alongside their units and sources.
function collection() {
  const receipt=(x,y,count,fill,color)=>at(x,y,
    path('M0 0H121V85L106 76L91 85L76 76L61 85L46 76L31 85L16 76L0 85Z',color,3,pale)+
    many(count,i=>box(12+25*(i%4),13+26*Math.floor(i/4),20,20,fill,color,2)));
  return cells(46,76,2,5,36,(x,y,c,r)=>box(x,y,29,29,r===4?ochre:pine,r===4?gold:jade,3))+
    path('M129 137H166Q201 137 201 108V78H290',jade,4)+
    path('M129 233H290',gold,4,'none','7 8')+
    arrow(248,78,290,78,jade)+arrow(248,233,290,233)+
    receipt(302,35,8,pine,jade)+receipt(302,190,2,ochre,gold);
}

function maintenance() {
  // Of the 33 in operating cash, 7 is essential and another 3 is uncertain.
  return box(42,52,396,48,pine,jade,4)+
    box(42,139,23*12,48,pine,jade,4)+box(318,139,36,48,warm,gold,3)+
    box(354,139,84,48,ochre,gold,4)+
    box(42,226,180,48,pine,jade,4)+box(222,226,216,48,hatch,rule,3)+
    many(34,i=>line(42+i*12,52,42+i*12,60,ink,2))+
    path('M318 139V121H354V139M318 187V204H354V187',ink,3)+
    arrow(262,114,310,114,gold,4,13)+arrow(410,114,361,114,gold,4,13);
}

function candy() {
  const sweet=(x,y,angle)=>at(x,y,rotate(angle,0,0,
    path('M-33 0L-71 -28V28ZM33 0L71 -28V28Z',gold,3,ochre)+
    box(-41,-31,82,62,pine,jade,4,26)+path('M-20 -29L-35 14M9 -29L-11 29M33 -14L19 28',jade,4)));
  return sweet(122,107,-17)+sweet(125,214,16)+
    many(2,i=>at(248+i*104,256,
      many(i?5:1,k=>at(0,-k*27,
        path('M0 0V-17H84V0A42 12 0 0 1 0 0Z',ink,3,ochre)+oval(42,-17,42,12,gold,3,pale)))))+
    arrow(248,137,399,45);
}

function incentives() {
  return oval(129,155,88,88,jade,4,pine)+
    path('M129 67A88 88 0 0 1 129 243Z',gold,4,ochre)+
    dot(129,155,35,base,ink,3)+
    many(3,i=>at(260+i*61,125,
      box(0,0,46,88,i?pale:pine,i?rule:jade,3,4)+
      line(0,22,46,22,ink,3)+line(12,-9,12,8,ink,4)+line(34,-9,34,8,ink,4)))+
    path('M260 103V86H306V103M260 228V245H428V228',gold,4)+
    dot(283,86,6)+dot(344,245,6);
}

function dueDates() {
  const amounts=[12393,10078,9300,5235,4972];
  return box(50,48,380,225,pale,ink,4,6)+line(51,94,429,94,ink,3)+
    amounts.map((num,i)=>at(94+i*73,0,
      line(0,32,0,62,jade,8)+dot(0,70,6,jade)+
      line(0,111,0,247,rule,2,'4 7')+
      box(-17,247-num/95,34,num/95,i?pine:ochre,i?jade:gold,3))).join('')+
    line(64,247,414,247,ink,3);
}

function buyback() {
  // 25 of 100 shares versus 12½. Each strip is 12½ shares.
  const ownership=(x,count)=>cells(x,66,8,8,22,(x,y,c,r)=>
    box(x,y,17,17,c>=8-count?hatch:pine,c>=8-count?rule:jade,2));
  return ownership(42,2)+ownership(267,1)+
    path('M174 58V44H211V58M421 58V44H437V58',ink,3)+
    arrow(45,275,204,250,gold)+arrow(270,250,429,275,gold);
}

function ledger() {
  // Gross margin and operating expenses as shares of Apple net sales.
  const pages=many(3,i=>box(60+i*17,68-i*16,266,218,i===2?pale:base,ink,3,4));
  return pages+path('M117 64H224M117 83H175',jade,4)+
    many(6,i=>line(116,109+23*i,337,109+23*i,rule,2))+
    many(3,i=>line(116+i*70,110,116+i*70,224,rule,2))+
    path('M126 169L135 179L153 156',gold,4)+
    line(362,216,428,274,ink,16)+dot(311,165,81,base,ink,6)+
    [46.21,46.91].map((m,i)=>{
      const h=[14.70,14.93][i]*2;
      return box(271+46*i,213-2*m,34,2*m,pine,jade,3)+
        box(271+46*i,213-2*m,34,h,ochre,gold,3);
    }).join('');
}

function distribution() {
  const fraction=11063/(11063+474);
  return oval(181,159,110,110,rule,31)+
    rotate(-90,181,159,oval(181,159,110,110,jade,31,'none',`${fraction*220*Math.PI} 800`,'butt'))+
    oval(181,159,74,74,rule,2,'none','4 8')+
    path('M165 45L226 24H404V99',gold,3)+dot(165,45,6)+
    many(4,i=>at(343,230-i*30,
      box(0,-17,90,24,ochre,gold,3,7)+oval(45,-17,45,10,gold,3,base)))+
    dot(181,159,5,ink)+line(181,159,165,45,gold,3);
}

function sensitivity() {
  const values=[66.85,98.42,129.56];
  return grid(55,43,370,225,6,5)+path('M55 37V268H437',ink,4)+
    values.map((v,i)=>at(119+i*120,268-1.5*v,
      box(-33,0,66,1.5*v,i===1?pine:hatch,i===1?jade:rule,3))).join('')+
    poly(values.map((v,i)=>[119+i*120,268-1.5*v]),gold,4)+
    values.map((v,i)=>dot(119+i*120,268-1.5*v,9)).join('');
}

function parentCash() {
  const changes=[74565,53022,-46537,-19983,10686,-3594];
  let sum=0;
  const y=n=>270-n/570;
  return grid(42,45,396,225,6,4)+line(35,270,445,270,ink,3)+
    changes.map((v,i)=>{
      const start=y(sum),end=y(sum+=v),x=50+56*i;
      return box(x,Math.min(start,end),38,Math.abs(end-start),v<0?ochre:pine,v<0?gold:jade,3)+
        line(x+39,end,x+56,end,ink,2,'3 4');
    }).join('')+box(386,y(sum),38,270-y(sum),hatch,ink,3);
}

function investment() {
  // Gross positive contributions before the two impairment lines.
  const values=[193795,132951,63307],total=values.reduce((a,b)=>a+b);
  let angle=0;
  return values.map((n,i)=>{
    const span=n*360/total;
    const arc=rotate(angle-90,235,161,oval(235,161,92,92,[jade,gold,ink][i],60,'none',
      `${span*Math.PI*92/180} 800`,'butt'));
    angle+=span;
    return arc;
  }).join('')+oval(235,161,136,136,rule,2,'none','3 9')+
    path('M157 77L95 46H34M323 155L383 95H441M156 240L103 269H51',ink,3)+
    dot(235,161,9,ink);
}

function combined() {
  return [[.727,.258],[.740,.236]].map(([claims,expenses],i)=>at(48,70+102*i,
    box(0,0,384,66,pale,ink,3)+
    box(0,0,384*claims,66,pine,jade,3)+
    box(384*claims,0,384*expenses,66,warm,gold,2)+
    line(384*(claims+expenses),-13,384*(claims+expenses),79,gold,4))).join('')+
    many(11,i=>line(48+38.4*i,147,48+38.4*i,160,rule,2.5))+
    line(432,43,432,276,ink,3,'5 8')+arrow(321,49,415,49);
}

function peers() {
  const amounts=[[449.60,535.05],[262.29,362.84],[1266.07,1347.78],[1069.35,1540.78],[428.69,466.46]];
  return grid(49,46,385,224,5,4)+
    amounts.map(([a,b],i)=>at(59+77*i,270,box(0,-a/7,22,a/7,hatch,ink,2.5)+
      box(29,-b/7,22,b/7,i===3?ochre:pine,i===3?gold:jade,3))).join('')+
    line(38,270,441,270,ink,3);
}

function sweep() {
  const move=(y,flip)=>at(0,y,
    line(45,0,442,0,ink,2,'8 7')+
    [82,51,21,47,65,35,12,40,22,-26,37,54,66,77].map((v,i,ys)=>{
      const prev=ys[i-1]??96;
      const factor=i>9&&flip?-1:1;
      const a=prev*(i>10?factor:1)*.72,b=v*factor*.72,color=i===9?gold:i>9&&flip?ink:jade;
      return at(55+i*28,0,line(0,Math.min(a,b)-7,0,Math.max(a,b)+7,color,3)+
        box(-8,Math.min(a,b),16,Math.abs(b-a),a>b?pine:base,color,3));
    }).join(''));
  return move(66,false)+move(218,true);
}

function forecast() {
  const past=[[47,212],[91,165],[124,193],[174,123],[216,172],[247,155]];
  return grid(48,42,384,230,8,5)+
    box(247,42,46,230,hatch,rule,2)+
    poly(past,ink,5)+past.map(p=>dot(...p,6,ink)).join('')+
    many(7,i=>path(`M247 155Q307 ${111+i*14} 354 ${130+i*12}T437 ${50+i*32}`,i===3?jade:rule,i===3?5:2,'none','6 6'))+
    arrow(293,255,433,255)+dot(247,155,9);
}

function settlement() {
  return grid(53,42,371,230,4,5)+
    [[3000,2000],[3400,2040],[2800,1980]].map(([equity,margin],i)=>at(93+i*145,272,
      box(-30,-equity/15,60,equity/15,pine,jade,3)+box(-30,-margin/15,60,margin/15,hatch,ink,3))).join('')+
    arrow(134,70,197,49,jade)+arrow(279,47,342,82,gold)+
    line(42,272,435,272,ink,3);
}

function payback() {
  return grid(49,48,381,220,6,5)+
    path('M49 268L303 121L49 174Z','none',0,ochre)+
    path('M303 121L430 48V94Z','none',0,pine)+
    path('M49 36V268H443',ink,4)+line(49,268,430,48,jade,5)+line(49,174,430,94,gold,5)+
    line(303,121,303,268,ink,3,'6 7')+dot(303,121,10,ink);
}

function books() {
  return path('M42 67Q138 31 240 80Q342 31 438 67V260Q332 229 240 277Q148 229 42 260Z',ink,4,pale)+
    path('M240 80V277M56 249Q142 220 232 264M424 249Q338 220 248 264',ink,3)+
    many(6,i=>path(`M74 ${92+i*24}Q139 ${73+i*24} 208 ${106+i*24}`,rule,3))+
    many(3,i=>path(`M${78+53*i} 87v131`,rule,2))+
    [54,91,66,110].map((h,i)=>box(273+i*34,208-h,22,h,i===3?ochre:pine,i===3?gold:jade,3)).join('')+
    path('M85 108Q136 95 206 129M85 180Q136 167 206 201',gold,3);
}

export const finance={
  'financial-statements-01-three-statements':collection,
  'financial-statements-02-owner-earnings':maintenance,
  'financial-statements-03-returns-and-capital-allocation':candy,
  'financial-statements-04-management-incentives':incentives,
  'financial-statements-05-liquidity-risk':dueDates,
  'financial-statements-06-value-and-price':buyback,
  'financial-statements-07-annual-report-practice':ledger,
  'financial-statements-08-cpic-profit-quality':distribution,
  'financial-statements-09-nci-new-business-value':sensitivity,
  'financial-statements-10-pingan-capital-allocation':parentCash,
  'financial-statements-11-china-life-asset-liability':investment,
  'financial-statements-12-picc-underwriting-discipline':combined,
  'financial-statements-13-insurer-comparison':peers,
  'smart-money-concepts':sweep,
  'kronos-financial-foundation-model':forecast,
  'futures-trading-and-arbitrage':settlement,
  'llm-deployment-roi':payback,
  'series-reading-financial-statements':books,
};
