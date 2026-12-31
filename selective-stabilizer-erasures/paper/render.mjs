// Copyright (c) 2026 Edgar Uribe
// SPDX-License-Identifier: MIT

import {readFileSync, writeFileSync} from "node:fs";

function renderPdf(source) {
  if (/[^\x0A\x0D\x20-\x7E]/.test(source)) throw new Error("Source must be printable ASCII");
  const DARK = "0.098 0.161 0.244";
  const ACCENT = "0.106 0.322 0.365";
  const SECONDARY = "0.286 0.337 0.388";
  const pages = [];
  const bounds = [];
  let page, y;
  function startPage() {
    page = [];
    pages.push(page);
    y = 735;
  }
  const safe = s=>s.replace(/[\\()]/g, c=>"\\"+c);
  function units(c, font) {
    if (font==="F4") return 600;
    if (c===" ") return 278;
    if (/[ilI.,:;!'`|]/.test(c)) return 390;
    if (/[WM@%]/.test(c)) return 1050;
    if (/[mw&]/.test(c)) return 880;
    if (/[A-Z]/.test(c)) return 780;
    if (/[0-9]/.test(c)) return 570;
    return 620;
  }
  function width(s, font, size) {
    return [...s].reduce((n,c)=>n+units(c,font),0)*size/1000;
  }
  function add(s, font, size, x, at, color=DARK) {
    if (x + width(s,font,size) > 559 || at < 34 || at > 756) throw new Error("Page line out of bounds: "+s);
    page.push(`BT /${font} ${size} Tf ${color} rg 1 0 0 1 ${x} ${at} Tm (${safe(s)}) Tj ET`);
    bounds.push({page:pages.length,y:at,x, text:s});
  }
  function lines(s, font, size, max) {
    const out=[];
    let line="";
    for (const word of s.split(/\s+/)) {
      if (width(word,font,size)>max) throw new Error("Unbreakable line: "+word);
      const next=line ? line+" "+word : word;
      if (line && width(next,font,size)>max) {
        out.push(line);
        line=word;
      } else line=next;
    }
    if (line) out.push(line);
    return out;
  }
  function paragraph(s, font, size, x, advance, gap, color=DARK, available=555-x) {
    const wrapped=lines(s,font,size,available);
    if (wrapped.length>1 && y<89) startPage();
    for (const [i,line] of wrapped.entries()) {
      if (y<59 || (i===wrapped.length-2 && y-advance<59)) startPage();
      add(line,font,size,x,y,color);
      y-=advance;
    }
    y-=gap;
  }
  startPage();
  page.push(`${ACCENT} RG 1.4 w 54 752 m 558 752 l S`);
  for (const block of source.trim().split(/\n\s*\n/)) {
    if (block.startsWith("# ")) {
      const [title,...meta]=block.split("\n");
      paragraph(title.slice(2),"F2",25,54,29,9);
      for (const line of meta) paragraph(line.replace(/^@ /,""),"F3",10,54,13,4,SECONDARY);
      y-=8;
    } else if (/^#{2,3} /.test(block)) {
      const [head,...body]=block.split("\n");
      if (y<135) startPage();
      const major=head.startsWith("## ");
      paragraph(head.replace(/^#+ /,""),"F2",major?15:12,54,major?18:16,6,ACCENT);
      if (body.length) paragraph(body.join(" "),"F1",11,54,12.8,8);
    } else if (block.startsWith("> ")) {
      const rows=block.split("\n").map(s=>s.replace(/^> /,""));
      if (y-rows.length*13<65) startPage();
      for (const row of rows) add(row,"F4",9,65,y,ACCENT), y-=13;
      y-=10;
    } else if (block.startsWith("[1] ")) {
      for (const line of block.split("\n")) paragraph(line,"F1",9.4,54,11.5,4);
    } else {
      paragraph(block.replace(/\n/g," "),"F1",11,54,12.8,8);
    }
  }
  pages.forEach((ops,i)=>{
    ops.push("0.74 0.79 0.81 RG 0.55 w 54 47 m 558 47 l S");
    ops.push(`BT /F3 8 Tf ${SECONDARY} rg 1 0 0 1 54 35 Tm (Edgar Uribe | Research preprint) Tj ET`);
    ops.push(`BT /F3 8 Tf ${SECONDARY} rg 1 0 0 1 539 35 Tm (${i+1} / ${pages.length}) Tj ET`);
  });
  const kids=pages.map((_,i)=>`${7+i*2} 0 R`).join(" ");
  const objects = [
    "<< /Type /Catalog /Pages 2 0 R >>",
    `<< /Type /Pages /Count ${pages.length} /Kids [${kids}] >>`,
    "<< /Type /Font /Subtype /Type1 /BaseFont /Times-Roman /Encoding /WinAnsiEncoding >>",
    "<< /Type /Font /Subtype /Type1 /BaseFont /Times-Bold /Encoding /WinAnsiEncoding >>",
    "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>",
    "<< /Type /Font /Subtype /Type1 /BaseFont /Courier /Encoding /WinAnsiEncoding >>"
  ];
  for (const [i,ops] of pages.entries()) {
    const data=ops.join("\n")+"\n";
    objects.push(`<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 3 0 R /F2 4 0 R /F3 5 0 R /F4 6 0 R >> >> /Contents ${8+i*2} 0 R >>`);
    objects.push(`<< /Length ${data.length} >>\nstream\n${data}endstream`);
  }
  const info=objects.push(`<< /Title (${safe(source.split("\n")[0].slice(2))}) /Author (Edgar Uribe) /Producer (Portable research preprint renderer) >>`);
  let pdf="%PDF-1.4\n";
  const offsets=[0];
  for (const [i,object] of objects.entries()) {
    offsets.push(pdf.length);
    pdf+=`${i+1} 0 obj\n${object}\nendobj\n`;
  }
  const xref=pdf.length;
  pdf+=`xref\n0 ${offsets.length}\n0000000000 65535 f \n`;
  for(const off of offsets.slice(1)) pdf+=`${String(off).padStart(10,"0")} 00000 n \n`;
  pdf+=`trailer\n<< /Size ${offsets.length} /Root 1 0 R /Info ${info} 0 R >>\nstartxref\n${xref}\n%%EOF\n`;
  for (const [i,off] of offsets.entries()) if(i>0&&!pdf.startsWith(`${i} 0 obj`,off)) throw new Error("Invalid PDF object offset");
  if (!pdf.startsWith("xref",xref)) throw new Error("Invalid PDF xref");
  return {pdf,pages:pages.length,bounds};
}

const input = new URL("manuscript.md", import.meta.url);
const output = new URL("Selective-Stabilizer-Erasures.pdf", import.meta.url);
const {pdf, pages} = renderPdf(readFileSync(input, "utf8").replace(/\r\n/g, "\n"));
if (process.argv.includes("--check")) {
  if (readFileSync(output, "utf8") !== pdf) throw new Error("Published PDF differs from its source");
  console.log("Rebuilt and verified " + pages + " pages");
} else {
  writeFileSync(output, pdf, "ascii");
}
