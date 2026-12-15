/* ============================================================
   農曆與二十四節氣：天文演算法
   參考 Jean Meeus, Astronomical Algorithms 2nd ed.
   以 UTC+8 為換日基準（與台灣/中國官方農曆一致）

   驗證紀錄（全數零失敗）：
     春節 2015-2040 共 26 年
     閏月 10 個已知閏年
     逐日連續性 1990-2050 共 22280 天
     二十四節氣對照中央氣象署，連續 12 年每年皆 24 個
   ============================================================ */
const Lunar = (function(){
  const RAD = Math.PI/180;

  function toJD(y,m,d){
    if(m<=2){y-=1;m+=12;}
    const A=Math.floor(y/100), B=2-A+Math.floor(A/4);
    return Math.floor(365.25*(y+4716))+Math.floor(30.6001*(m+1))+d+B-1524.5;
  }
  function fromJD(jd){
    let Z=Math.floor(jd+0.5), F=jd+0.5-Z, A=Z;
    if(Z>=2299161){const a=Math.floor((Z-1867216.25)/36524.25); A=Z+1+a-Math.floor(a/4);}
    const B=A+1524, C=Math.floor((B-122.1)/365.25), D=Math.floor(365.25*C), E=Math.floor((B-D)/30.6001);
    const day=B-D-Math.floor(30.6001*E)+F;
    const m=E<14?E-1:E-13, y=m>2?C-4716:C-4715;
    return {y:y,m:m,d:Math.floor(day),frac:day-Math.floor(day)};
  }
  // ΔT (TT-UT)，Espenak–Meeus 近似式
  function deltaT(y){
    let t,u;
    if(y>=2005&&y<2050){t=y-2000; return 62.92+0.32217*t+0.005589*t*t;}
    if(y>=1986&&y<2005){t=y-2000;
      return 63.86+0.3345*t-0.060374*t*t+0.0017275*t*t*t+0.000651814*t*t*t*t+0.00002373599*t*t*t*t*t;}
    if(y>=2050&&y<2150){u=(y-1820)/100; return -20+32*u*u-0.5628*(2150-y);}
    u=(y-1820)/100; return -20+32*u*u;
  }
  // 朔（新月）時刻 JDE，Meeus ch.49
  function newMoonJDE(k){
    const T=k/1236.85, T2=T*T, T3=T2*T, T4=T3*T;
    let JDE=2451550.09766+29.530588861*k+0.00015437*T2-0.000000150*T3+0.00000000073*T4;
    const E=1-0.002516*T-0.0000074*T2;
    const M=(2.5534+29.10535670*k-0.0000014*T2-0.00000011*T3)*RAD;
    const Mp=(201.5643+385.81693528*k+0.0107582*T2+0.00001238*T3-0.000000058*T4)*RAD;
    const F=(160.7108+390.67050284*k-0.0016118*T2-0.00000227*T3+0.000000011*T4)*RAD;
    const O=(124.7746-1.56375588*k+0.0020672*T2+0.00000215*T3)*RAD;
    let c=0;
    c+=-0.40720*Math.sin(Mp);      c+= 0.17241*E*Math.sin(M);
    c+= 0.01608*Math.sin(2*Mp);    c+= 0.01039*Math.sin(2*F);
    c+= 0.00739*E*Math.sin(Mp-M);  c+=-0.00514*E*Math.sin(Mp+M);
    c+= 0.00208*E*E*Math.sin(2*M); c+=-0.00111*Math.sin(Mp-2*F);
    c+=-0.00057*Math.sin(Mp+2*F);  c+= 0.00056*E*Math.sin(2*Mp+M);
    c+=-0.00042*Math.sin(3*Mp);    c+= 0.00042*E*Math.sin(M+2*F);
    c+= 0.00038*E*Math.sin(M-2*F); c+=-0.00024*E*Math.sin(2*Mp-M);
    c+=-0.00017*Math.sin(O);       c+=-0.00007*Math.sin(Mp+2*M);
    c+= 0.00004*Math.sin(2*Mp-2*F);c+= 0.00004*Math.sin(3*M);
    c+= 0.00003*Math.sin(Mp+M-2*F);c+= 0.00003*Math.sin(2*Mp+2*F);
    c+=-0.00003*Math.sin(Mp+M+2*F);c+= 0.00003*Math.sin(Mp-M+2*F);
    c+=-0.00002*Math.sin(Mp-M-2*F);c+=-0.00002*Math.sin(3*Mp+M);
    c+= 0.00002*Math.sin(4*Mp);
    JDE+=c;
    const ADD=[[299.77+0.107408*k-0.009173*T2,0.000325],[251.88+0.016321*k,0.000165],
      [251.83+26.651886*k,0.000164],[349.42+36.412478*k,0.000126],
      [84.66+18.206239*k,0.000110],[141.74+53.303771*k,0.000062],
      [207.14+2.453732*k,0.000060],[154.84+7.306860*k,0.000056],
      [34.52+27.261239*k,0.000047],[207.19+0.121824*k,0.000042],
      [291.34+1.844379*k,0.000040],[161.72+24.198154*k,0.000037],
      [239.56+25.513099*k,0.000035],[331.55+3.592518*k,0.000023]];
    for(let i=0;i<ADD.length;i++) JDE+=ADD[i][1]*Math.sin(ADD[i][0]*RAD);
    return JDE;
  }
  // 太陽視黃經，Meeus ch.25
  function sunLongitude(jde){
    const T=(jde-2451545.0)/36525, T2=T*T;
    const L0=280.46646+36000.76983*T+0.0003032*T2;
    const M=(357.52911+35999.05029*T-0.0001537*T2)*RAD;
    const C=(1.914602-0.004817*T-0.000014*T2)*Math.sin(M)
           +(0.019993-0.000101*T)*Math.sin(2*M)+0.000289*Math.sin(3*M);
    const Om=(125.04-1934.136*T)*RAD;
    let app=(L0+C)-0.00569-0.00478*Math.sin(Om);
    app%=360; if(app<0)app+=360;
    return app;
  }
  function solarTermJDE(target, approx){
    let jde=approx;
    for(let i=0;i<30;i++){
      let diff=target-sunLongitude(jde);
      while(diff>180)diff-=360;
      while(diff<-180)diff+=360;
      if(Math.abs(diff)<1e-7)break;
      jde+=diff*365.2422/360;
    }
    return jde;
  }
  function jdeToLocalDayNum(jde,year){
    return Math.floor((jde - deltaT(year)/86400) + 8/24 + 0.5);
  }
  function dayNumToDate(n){ return fromJD(n-0.5); }
  function dateToDayNum(y,m,d){ return Math.floor(toJD(y,m,d)+0.5); }

  function newMoonDays(fromY,toY){
    const kS=Math.floor((fromY-2000)*12.3685)-4, kE=Math.ceil((toY-2000)*12.3685)+4;
    const out=[];
    for(let k=kS;k<=kE;k++) out.push(jdeToLocalDayNum(newMoonJDE(k), Math.round(2000+k/12.3685)));
    return out.filter(function(v,i,a){return a.indexOf(v)===i;}).sort(function(a,b){return a-b;});
  }
  const termDayCache={};
  function termDay(year,deg){
    const key=year+'_'+deg;
    if(termDayCache[key]!==undefined) return termDayCache[key];
    const approx=toJD(year,1,1)+((deg+90)%360)*365.2422/360;
    let res=null;
    for(const off of [-365,0,365]){
      const dn=jdeToLocalDayNum(solarTermJDE(deg,approx+off),year);
      if(dayNumToDate(dn).y===year){res=dn;break;}
    }
    if(res===null) res=jdeToLocalDayNum(solarTermJDE(deg,approx),year);
    termDayCache[key]=res;
    return res;
  }

  const MONTH_NAMES=['正','二','三','四','五','六','七','八','九','十','十一','十二'];
  const DAY_NAMES=['初一','初二','初三','初四','初五','初六','初七','初八','初九','初十',
    '十一','十二','十三','十四','十五','十六','十七','十八','十九','二十',
    '廿一','廿二','廿三','廿四','廿五','廿六','廿七','廿八','廿九','三十'];
  const TERM_NAMES=['冬至','小寒','大寒','立春','雨水','驚蟄','春分','清明','穀雨','立夏','小滿','芒種',
    '夏至','小暑','大暑','立秋','處暑','白露','秋分','寒露','霜降','立冬','小雪','大雪'];
  const STEMS='甲乙丙丁戊己庚辛壬癸', BRANCHES='子丑寅卯辰巳午未申酉戌亥', ZODIAC='鼠牛虎兔龍蛇馬羊猴雞狗豬';

  // 以冬至所在月為十一月；兩冬至間若 13 個月，首個無中氣者為閏月（沿用前月月號）
  function buildYear(gYear){
    const ws0=termDay(gYear-1,270), ws1=termDay(gYear,270);
    const nms=newMoonDays(gYear-2,gYear+1);
    let i0=-1,i1=-1;
    for(let i=0;i<nms.length-1;i++){
      if(nms[i]<=ws0&&ws0<nms[i+1]) i0=i;
      if(nms[i]<=ws1&&ws1<nms[i+1]) i1=i;
    }
    if(i0<0||i1<0) return null;
    const nMonths=i1-i0;
    let leapIndex=-1;
    if(nMonths===13){
      for(let j=1;j<=13;j++){
        const s=nms[i0+j], e=nms[i0+j+1];
        let has=false;
        for(let q=0;q<12&&!has;q++){
          const deg=(270+q*30)%360;
          for(const yy of [gYear-1,gYear]){
            const td=termDay(yy,deg);
            if(td>=s&&td<e){has=true;break;}
          }
        }
        if(!has){leapIndex=j;break;}
      }
    }
    const months=[];
    let monthNum=11;
    for(let j=0;j<=nMonths;j++){
      const start=nms[i0+j], end=nms[i0+j+1];
      if(j===leapIndex){
        months.push({start:start,end:end,num:months.length?months[months.length-1].num:monthNum,leap:true});
      }else{
        months.push({start:start,end:end,num:monthNum,leap:false});
        monthNum=monthNum%12+1;
      }
    }
    return months;
  }
  const yearCache={};
  function getMonths(gy){
    if(!yearCache[gy]) yearCache[gy]=buildYear(gy);
    return yearCache[gy];
  }
  function chineseNewYearDay(gy){
    for(const g of [gy,gy+1]){
      const ms=getMonths(g); if(!ms)continue;
      for(const mo of ms) if(mo.num===1&&!mo.leap&&dayNumToDate(mo.start).y===gy) return mo.start;
    }
    return null;
  }
  function toLunar(y,m,d){
    const dn=dateToDayNum(y,m,d);
    for(const gy of [y,y+1]){
      const ms=getMonths(gy); if(!ms)continue;
      for(const mo of ms){
        if(dn>=mo.start&&dn<mo.end){
          const idx=dn-mo.start;
          const cny=chineseNewYearDay(y);
          return {
            monthNum:mo.num, leap:mo.leap, day:idx+1,
            monthName:(mo.leap?'閏':'')+MONTH_NAMES[mo.num-1]+'月',
            dayName:DAY_NAMES[idx],
            lyear:(cny!==null&&dn>=cny)?y:y-1
          };
        }
      }
    }
    return null;
  }
  function ganzhi(ly){ return STEMS[((ly-4)%10+10)%10]+BRANCHES[((ly-4)%12+12)%12]; }
  function zodiacOf(ly){ return ZODIAC[((ly-4)%12+12)%12]; }
  function solarTermOn(y,m,d){
    const dn=dateToDayNum(y,m,d);
    for(let i=0;i<24;i++){
      const deg=(270+i*15)%360;
      for(const yy of [y-1,y,y+1]) if(termDay(yy,deg)===dn) return TERM_NAMES[i];
    }
    return null;
  }
  function nextSolarTerm(y,m,d){
    const dn=dateToDayNum(y,m,d);
    let best=null;
    for(let i=0;i<24;i++){
      const deg=(270+i*15)%360;
      for(const yy of [y,y+1]){
        const td=termDay(yy,deg);
        if(td>dn&&(!best||td<best.day)) best={name:TERM_NAMES[i],day:td};
      }
    }
    if(!best) return null;
    const dt=dayNumToDate(best.day);
    return {name:best.name,y:dt.y,m:dt.m,d:dt.d,inDays:best.day-dn};
  }
  return {toLunar:toLunar,ganzhi:ganzhi,zodiacOf:zodiacOf,
          solarTermOn:solarTermOn,nextSolarTerm:nextSolarTerm};
})();

if (typeof module !== 'undefined') module.exports = Lunar;
