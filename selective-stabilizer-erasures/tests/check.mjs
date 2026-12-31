// Copyright (c) 2026 Edgar Uribe
// SPDX-License-Identifier: MIT
function exactChecks() {
 const eq=(actual, expected, name)=>{
   if(JSON.stringify(actual)!==JSON.stringify(expected))throw new Error(name+": "+JSON.stringify(actual));
 };
 const subset=(x,y)=>(x&y)===x;
 function vectors(p,c){
  return Array.from({length:p**c},(_,n)=>Array.from({length:c},(_,j)=>Math.floor(n/p**j)%p));
 }
 function maps(p,c){
  const all=vectors(p,c);
  return all.flatMap(x=>all.map(y=>[x,y]));
 }
 const dot=(a,b,p)=>a.reduce((s,v,j)=>s+v*b[j],0)%p;
 function kills(g,v,p){return g.every(row=>dot(row,v,p)===0);}
 const result=[];
 const lineVectors=[[1,0],[0,1],[1,1]];
 const binary=maps(2,2);
 const categories=Array(8).fill(0);
 for(const g of binary){
   let mask=0;
   lineVectors.forEach((v,j)=>{if(kills(g,v,2))mask|=1<<j;});
   categories[mask]++;
 }
 eq(categories,[6,3,3,0,3,0,0,1],"one-site generating polynomial");
 result.push("One-site generating polynomial");
 const histAll=[0,0,0], histNoLocal=[0,0,0], histLocal=[0,0,0];
 const binaryCounts=Array.from({length:3},()=>Array(3).fill(0));
 for(const a of binary)for(const b of binary){
   const counts=lineVectors.map(v=>Number(kills(a,v,2))+Number(kills(b,v,2)));
   histAll[2-Math.max(...counts)]++;
   histNoLocal[2-counts[1]]++;
   histLocal[2-Math.max(counts[1],counts[2])]++;
   binaryCounts[counts[1]][counts[2]]++;
   for(const choices of [[0,1,2],[1],[1,2]]){
     for(let J=0;J<4;J++){
       const existence=choices.some(i=>(subset(1,J)||kills(a,lineVectors[i],2))&&(subset(2,J)||kills(b,lineVectors[i],2)));
       if(!existence)continue;
       if(!choices.some(i=>subset((kills(a,lineVectors[i],2)?0:1)|(kills(b,lineVectors[i],2)?0:2),J)))throw new Error("support criterion");
     }
   }
 }
 eq(histAll,[46,174,36],"three binary lines");
 eq(histNoLocal,[16,96,144],"binary quotient with i=0");
 eq(histLocal,[31,144,81],"binary quotient with i=1");
 eq(binaryCounts,[[81,54,9],[54,36,6],[9,6,1]],"exact pairwise independence");
 result.push("Binary two-site and local-stabilizer distributions");
 const v3=vectors(2,3),g3=maps(2,3);
 const sp=new Set([1]);
 for(let a=1;a<8;a++)sp.add(1|(1<<a));
 for(let a=1;a<8;a++)for(let b=a+1;b<8;b++)sp.add(1|(1<<a)|(1<<b)|(1<<(a^b)));
 sp.add(255);
 const spaces=[...sp];
 const size=mask=>v3.filter((_,i)=>mask&(1<<i)).length;
 const annihilate=(g,U)=>v3.every((v,i)=>!((1<<i)&U)||kills(g,v,2));
 for(const U of spaces)for(const V of spaces){
   const one= g3.filter(g=>annihilate(g,U)).length;
   const two= g3.filter(g=>annihilate(g,V)).length;
   const both=g3.filter(g=>annihilate(g,U)&&annihilate(g,V)).length;
   if(both*g3.length!==one*two*size(U&V)**2)throw new Error("common covariance formula");
   const intersection=U&V;
   const nLine=spaces.filter(L=>size(L)===2&&subset(L,intersection)).length;
   const nPlane=spaces.filter(P=>size(P)===4&&subset(P,intersection)).length;
   if(3*nLine+6*nPlane!==size(intersection)**2-1)throw new Error("Gaussian features");
 }
 result.push("All 256 binary three-dimensional covariance pairs");
 const planes=spaces.filter(v=>size(v)===4);
 const symplectic=planes.filter(plane=>{
   const points=v3.filter((_,i)=>i>0&&plane&(1<<i));
   return (points[0][0]*points[1][1]+points[0][1]*points[1][0])%2!==0;
 });
 eq([planes.length,symplectic.length],[7,4],"plane classes at rank two");
 const goodSingle=g3.filter(g=>symplectic.some(U=>annihilate(g,U))).length;
 eq(goodSingle,13,"single-site possibility of a supported pair");
 result.push("Alternating planes and coherent two-site example");
 const ternary=maps(3,2);
 const tab=Array.from({length:2},()=>[0,0]);
 for(const g of ternary)tab[Number(kills(g,[1,0],3))][Number(kills(g,[1,1],3))]++;
 eq(tab,[[64,8],[8,1]],"ternary line independence");
 result.push("Ternary finite independence");
 return result;
}

for (const name of exactChecks()) console.log("PASS "+name);
