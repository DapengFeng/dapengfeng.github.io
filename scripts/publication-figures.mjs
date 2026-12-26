// Original conceptual illustrations. Coordinates are diagram units, never measurements.
const jade='#81e4c1', gold='#ffd087', blue='#92cbff', line='#537467', dark='#101c18';
const series=(n,fn)=>Array.from({length:n},(_,i)=>fn(i)).join('');
const path=(d,c=line,w=1,extra='')=>`<path d="${d}" stroke="${c}" stroke-width="${w}" ${extra}/>`;
const disk=(x,y,r,c=jade)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${c}"/>`;
const ellipse=(x,y,rx,ry,c=jade,angle=0)=>`<ellipse transform="translate(${x} ${y}) rotate(${angle})" rx="${rx}" ry="${ry}" stroke="${c}" stroke-width="1.7" fill="${c}" fill-opacity=".08"/>`;
const rect=(x,y,w,h,c=jade,opacity=.1)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" stroke="${c}" stroke-width="1.6" fill="${c}" fill-opacity="${opacity}"/>`;
const move=(x,y,art,angle=0)=>`<g transform="translate(${x} ${y}) rotate(${angle})">${art}</g>`;
const dash='stroke-dasharray="6 7"';
const layer=(n,art)=>`<g data-layer="${n}">${art}</g>`;
const target=(x,y,c=gold)=>ellipse(x,y,13,13,c)+disk(x,y,5,c);
const grid=(x,y,w,h,size=20)=>series(Math.floor(w/size)+1,i=>path(`M${x+i*size} ${y}v${h}`))+series(Math.floor(h/size)+1,i=>path(`M${x} ${y+i*size}h${w}`));
function rover(x,y,angle=0,c=jade) {
  return move(x,y,rect(-27,-17,54,34,c,.32)+[-1,1].map(k=>[-1,1].map(j=>rect(16*k-9,20*j-4,18,8,c,.68)).join('')).join('')+
    ellipse(3,0,10,10,c)+disk(3,0,4,c)+path('M18 0H27',c,4),angle);
}
function scan(x,y,angle,range) {
  return move(x,y,series(25,i=>{
    const a=(i-12)/16,r=range*(.78+.16*Math.sin(i*.63)+.06*Math.cos(2.1*i));
    const dx=Math.round(r*Math.cos(a)),dy=Math.round(r*Math.sin(a));
    return path(`M0 0L${dx} ${dy}`,jade,1,'opacity=".36"')+disk(dx,dy,2.6);
  }),angle);
}
const rooms=()=>path('M52 328V58H280V98M280 58H548V328H52 M146 58V179H218 M280 153V216H372V111H444 M491 111H548 M105 245H203V328 M280 270V328 M465 170V269H395 M345 270H293',line,6);
const maze=()=>rooms()+path('M108 277L108 207H247V130L196 111',jade,3,dash);
function exploration(uncertainty) {
  if(uncertainty) return rooms()+
    layer(0,series(4,i=>ellipse(107,153,29+i*11,13+i*8,blue,50))+rover(108,153,65,blue))+
    layer(1,path('M108 180V212H251V128H324V82H493',gold,4)+path('M108 180Q112 214 142 214H238Q260 214 260 241H416Q439 241 439 210V158Q439 134 467 134H488V82',jade,3,dash)+target(493,82)+ellipse(326,125,30,19,gold,-30)+ellipse(412,239,19,12,jade,15))+
    layer(2,rect(314,265,210,87,line,.72)+path('M333 338L355 312L377 317L405 294L428 298L453 294L480 297H508',blue,3)+path('M426 280V338M508 280V338',gold,2,dash));
  return layer(0,grid(53,59,200,260)+maze()+rover(194,111,180))+
    layer(1,path('M455 70V124H488V168M346 261V312M215 247H247',blue,5,dash)+target(454,95)+path('M509 65l19 19m0-19-19 19M509 84L467 94',gold,2,dash))+
    layer(2,path('M205 111H232Q249 111 249 135V216Q249 243 284 243H392Q424 243 424 212V165Q424 142 451 142H456Q466 142 466 127V105Q466 95 454 95',jade,4)+disk(466,127,6)+disk(249,216,6)+disk(424,162,6));
}
function corridor() {
  return series(9,i=>{
    const h=152/(1+i*.47),w=h*1.61;
    return rect(Math.round(300-w),Math.round(181-h),Math.round(2*w),Math.round(2*h),line,0);
  })+series(9,i=>path(`M${56+61*i} 333L300 181M${56+61*i} 29L300 181`));
}
function tunnel(dataset) {
  return layer(0,corridor()+series(4,i=>ellipse(300,160,14+i*5,27+i*15,gold))+path('M300 58V274',gold,2,dash))+
    layer(1,scan(134,249,-45,141)+rover(134,249,-45)+
      (dataset?series(3,i=>path(`M68 ${301+i*12}h26l6 -7 6 13 7 -6h42l7 -6 6 11 6 -5h45`,[gold,jade,blue][i],2)):
        path('M168 219L225 162H313M225 162V104',blue,3)+target(225,162,blue)))+
    layer(2,rect(335,191,216,150,line,.83)+path('M355 304Q393 220 465 272T527 218',blue,4)+
      path('M355 311Q398 229 467 283T533 218',jade,3,dash)+(dataset?'':disk(464,210,7,gold)+path('M464 210V272',gold,2,dash)));
}
function cartgs() {
  const splats=series(48,i=>{
    const x=Math.round(434+84*Math.sin(2.4*i)*Math.sqrt(i/48)),y=Math.round(246+81*Math.cos(2.4*i)*Math.sqrt(i/48));
    return ellipse(x,y,10+i%6*4,4+i%6,[jade,blue,gold][i%3],i*37%180);
  });
  return layer(0,series(6,i=>path(`M65 ${92+30*i}H190L271 118`,jade,1.8)+series(4,j=>rect(62+32*j,82+30*i,22,20,jade,(j+1)/7))))+
    layer(1,series(4,i=>move(224+60*i,50+i*9,rect(0,0,69,75,i===1?gold:blue,.59)+path('M4 58L29 29 45 52 52 39 66 58Z',dark,2)+disk(51,18,7,dark)+disk(34,88,4,i===1?gold:blue)+(i===1?disk(47,88,4,gold):''),-9))+path('M273 149L395 292 M456 160L494 194',blue,2,dash))+
    layer(2,splats+series(3,i=>path(`M${312+i*57} ${285+i*32}l12 12m-12 0 12-12`,gold,2)));
}
function fleet(dataset) {
  const poses=[[104,94,14],[199,284,-66],[431,119,139]];
  const local=poses.map(([x,y,a],i)=>path([`M43 185Q80 170 60 150T104 94`,`M61 326Q102 293 134 314T199 284`,`M548 92Q524 164 483 117T431 119`][i],jade,3,dash)+scan(x,y,a,123)+rover(x,y,a)).join('');
  const middle=dataset?series(3,i=>path(`M211 ${157+i*27}h150`,line,2)+series(i+4,j=>disk(220+j*120/(i+3),157+i*27,5,[jade,blue,gold][i])))+path('M218 132V239M339 132V239',gold,2,dash):
    path('M135 97L401 117 215 263 116 121Z',gold,3,dash)+ellipse(104,94,58,58,gold)+ellipse(199,284,57,57,gold);
  const joint=path('M334 302C376 341 519 319 535 286S452 194 402 258 455 324 510 296',blue,3)+path('M333 311C376 352 530 330 544 285S450 187 396 251 449 333 514 303',jade,3,dash);
  return layer(0,local)+layer(1,middle)+layer(2,joint+(dataset?'':path('M237 288L370 318M449 151L491 237M127 133L399 251',blue,1.6,dash)+target(399,251,blue)+target(491,237,blue)+target(370,318,blue)));
}
function loop() {
  return layer(0,path('M75 281Q46 128 132 89T312 72Q362 80 336 164L295 260',jade,4,dash)+scan(99,115,20,135)+rover(99,115,20))+
    layer(1,move(449,142,series(6,i=>ellipse(0,0,17*i+11,17*i+11,gold))+series(20,i=>move(0,0,path('M10 0H96',gold,1)+path('M24 6H'+(31+Math.round(54*Math.abs(Math.cos(i)))),gold,5),i*18))))+
    layer(2,path('M295 260C267 363 135 360 114 290',blue,3,dash)+path('M295 260Q253 349 151 324L75 281',blue,4)+target(75,281,blue)+target(114,290,gold)+path('M383 211L315 288',blue,2,dash));
}
function aerial() {
  const car=(x,y)=>move(x,y,rect(-23,-10,46,20,blue,.6)+rect(-12,-8,20,16,dark,.6),-25);
  return layer(0,grid(40,81,160,200)+rect(40,81,160,200,jade)+car(66,130)+car(120,199))+
    layer(1,series(2,i=>move(302,115+159*i,ellipse(0,0,52,52,i?gold:jade)+path('M-65 0H65 M0 -65V65',line)+path(i?'M0 0L32 42':'M0 0L32 -42',i?gold:jade,3)+disk(32,i?42:-42,6,i?gold:jade)))+path('M212 177L263 112 M212 189L263 272',line,2,dash))+
    layer(2,series(3,i=>move(395+i*14,301-i*82,path('M0 0l93 27 73-46-93-27Z',blue,2,'fill="#152c34"')+move(87,-5,rect(-30,-15,60,30,blue),-25)+car(87,-5))));
}
function monocular() {
  const car=path('M0 37L15 32 36 6H94L120 29 148 33V62H0Z M27 31H108L88 13H43Z',jade,2)+ellipse(27,61,12,12)+ellipse(116,61,12,12);
  return layer(0,rect(30,60,180,112,jade)+move(45,74,car)+series(75,i=>disk(47+(13*i%149),225+(29*i%38)+(i%4)*6,2.6))+path('M46 167V277M194 167V277',jade,2,dash))+
    layer(1,path('M210 115L282 181M210 252L282 205',gold,2,dash)+series(6,i=>ellipse(289+i*11,192,21,84,gold)))+
    layer(2,path('M374 288L559 288L472 117Z M472 117V289',line,2)+move(394,155,car)+path('M380 137H532V246H380Z M532 137l37-26v100l-37 35 M569 111H418L380 137',blue,2.5));
}
function clustering() {
  const cube=path('M0 0l30 -16 30 16-30 16Z M0 0v36l30 16 30-16V0 M30 16V52',jade,2,'fill="#174336"');
  return layer(0,series(2,i=>move(48+i*15,104+119*i,cube+move(60,0,cube)+move(30,16,cube)+move(30,-20,cube)))+path('M107 109L123 224',jade,3,dash))+
    layer(1,series(3,i=>series(28,j=>disk(232+i*41+j*19%54,226-36*i+j*13%41,2.8,gold))+ellipse(258+i*41,245-36*i,43,29,gold,-25))+path('M214 274L394 117',gold,2,dash))+
    layer(2,series(2,i=>move(555,150+i*122,series(4,j=>rect(j*36,0,26,[62,25,83,39][j]+4*i,blue,.46))+path('M-6 0H146',blue,2),180)));
}

const diagrams={
  'ma-slam':[()=>exploration(false),[[82,93],[511,154],[335,183]]],
  'pul-slam':[()=>exploration(true),[[86,83],[382,177],[448,260]]],
  geode:[()=>tunnel(true),[[365,84],[69,202],[405,216]]],
  relead:[()=>tunnel(false),[[365,84],[179,146],[399,218]]],
  cartgs:[cartgs,[[106,282],[489,90],[313,241]]],
  s3e:[()=>fleet(true),[[56,62],[266,106],[470,275]]],
  colrio:[()=>fleet(false),[[54,174],[319,150],[470,275]]],
  'scl-slam':[loop,[[75,185],[420,275],[171,285]]],
  piefpn:[aerial,[[150,126],[302,192],[412,193]]],
  'point-guided':[monocular,[[115,192],[301,78],[487,291]]],
  'geometry-contrast':[clustering,[[62,183],[274,134],[476,185]]],
};
export function marker(id,i) {
  const [x,y]=diagrams[id][1][i];
  return `left:${(x/6).toFixed(1)}%;top:${(y/3.9).toFixed(1)}%`;
}
export function drawPaper(id) {
  const [draw]=diagrams[id];
  return `<div class="pub-vector"><svg aria-hidden="true" viewBox="0 0 600 390" fill="none" stroke-linecap="round" stroke-linejoin="round">${draw()}</svg></div>`;
}
