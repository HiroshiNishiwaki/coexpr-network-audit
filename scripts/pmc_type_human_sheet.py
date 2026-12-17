# Blind re-reading sheet for the network-type audit (判定基準_監査の人間ブラインド読み直し_計算前.md).
# 60 of the 180 excerpts, stratified by period x group (13 NR + 7 auto per period), seed 20261217.
# Hidden: year, period, PMC id, group, extractor label, AI label. Four-digit years in excerpts -> [year].
import json, random, re, csv, html, os
d = json.load(open("results/pmc_trend/type_reading_sample.json"))
random.seed(20261217)
pick = []
for p in ["2015-18", "2019-21", "2022-25"]:
    for g, k in [("NR", 13), ("auto", 7)]:
        idx = [i for i, r in enumerate(d) if r["period"] == p and r["group"] == g]
        pick += random.sample(idx, k)
random.shuffle(pick)
YEAR = re.compile(r"\b(19[9][0-9]|20[0-2][0-9])\b")
out = "results/pmc_trend/blind"; os.makedirs(out, exist_ok=True)
with open("release/blind_key_DO_NOT_OPEN.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["blind_id", "idx"])
    for n, i in enumerate(pick, 1): w.writerow([f"H{n:02d}", i])
DOI = re.compile(r"10\.\d{4,9}/\S+"); PMC = re.compile(r"\bPMC\d+\b"); NUM = re.compile(r"\b\d{7,8}\b")
mask = lambda c: YEAR.sub("[year]", NUM.sub("[id]", PMC.sub("[id]", DOI.sub("[doi]", c))))
items = [(f"H{n:02d}", [mask(c) for c in d[i]["ctx"]]) for n, i in enumerate(pick, 1)]
with open(f"{out}/answers.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["blind_id", "answer"]); [w.writerow([b, ""]) for b, _ in items]
RULE = ("A = this article's own WGCNA network type (signed / unsigned / signed hybrid) is stated. "
        "B = network type not stated, but only the TOM type or correlation type is. "
        "C = neither (general description of the method, a cited title, 'signed' used for another analysis, etc.).")
RULE_JA = ("A：この論文自身の WGCNA ネットワークの型（signed / unsigned / signed hybrid）が明記されている。"
           "B：ネットワークの型は明記されていないが、TOM の型や相関の型だけが書かれている。"
           "C：どちらでもない（手法の一般的な説明、引用文献の題名、別の解析の signed など）。")
with open(f"{out}/sheet.md", "w") as f:
    f.write("# Blind reading sheet (60 excerpts)\n\n" + RULE_JA + "\n\n" + RULE + "\n\n")
    for b, cs in items:
        f.write(f"## {b}\n\n" + "\n\n".join(f"> …{c}…" for c in cs) + f"\n\n判定（A/B/C）：\n\n")
e = html.escape
cards = "".join(
    f'<section id="{b}"><h2>{b}</h2>' + "".join(f"<blockquote>…{e(c)}…</blockquote>" for c in cs) +
    '<div class="ch">' + "".join(f'<label><input type="radio" id="{b}{v}" name="{b}" value="{v}"> {v}</label>' for v in "ABC") +
    "</div></section>" for b, cs in items)
HOT = '<script type="module">const h=self.claude?.hot,$=i=>document.getElementById(i),v=e=>/checkbox|radio/.test(e.type)?e.checked:e.value,was={},t={},L=new Promise(r=>addEventListener(\'DOMContentLoaded\',r)).then(()=>document.querySelectorAll(\'input,textarea,select\').forEach(e=>{if(/^[cr]|-o/.test(e.type)||!/[^a-z](file|select-m.*|pass(wd|words?|code|phrase|port)?|pwd|[a-z]*(secret|token)|(api|private)[\\W_]*keys?|cc(n.*)?|(credit|debit)?card(n.*)?|cv[vc]|security[\\W_]*(code|num.*)|ssn|iban|pin(code)?|t?otp|(account|routing)[\\W_]*n(um(ber)?|o)|one-time)[^a-z]/i.test([\'\',e.type,e.id,e.name,e.autocomplete,e.ariaLabel,e.placeholder,e.labels?.[0]?.textContent,\'\'].join().replace(/[A-Z]+/g,c=>\' \'+c)))was[e.id]=v(e)}));let n=0;for(const x of[\'keydown\',\'pointerdown\'])addEventListener(x,e=>e.isTrusted&&(n=0),true);addEventListener(\'input\',e=>{t[e.target.id]=1;h?.snapshot(()=>({_:Object.keys(t).filter(i=>i in was&&$(i)).map(i=>[i,was[i],v($(i))]),n:n+1}))},true);h?.ready(async d=>{await L;if((n=d.n|0)<9)d._?.forEach(([i,a,b])=>{const e=$(i),c=e&&v(e);if(e&&was[i]===a&&c!==b)if(b===!!b)e.click();else if(e.value=b,e.value!==b)e.value=c;else for(const x of[\'input\',\'change\'])e.dispatchEvent(new Event(x,{bubbles:true}))})})</script>'
page = f"""<!DOCTYPE html><html lang="ja"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Blind reading sheet</title>
<meta name="claude:search" content="A blind reading sheet of 60 short method excerpts. The reader marks each excerpt A, B or C for whether a co-expression network type is stated, then copies the answers as text. Plain one-column form with radio buttons.">
<style>:root{{color-scheme:light dark}}:root[data-theme=light]{{color-scheme:light}}:root[data-theme=dark]{{color-scheme:dark}}
body{{font:16px/1.55 system-ui,sans-serif;max-width:46rem;margin:auto;padding:1rem;color:light-dark(#222,#ddd);background:light-dark(#fff,#1b1b1b)}}
blockquote{{margin:.5rem 0;padding:.5rem .75rem;background:light-dark(#f4f4f2,#2a2a2a);border-left:3px solid #999;font-size:.95rem;word-break:break-word}}
.ch{{display:flex;gap:1.5rem;margin:.5rem 0 1.5rem}} .ch label{{font-size:1.15rem;min-width:44px;min-height:44px;padding:.5rem .8rem;border:1px solid #bbb;border-radius:6px}}
.rule{{background:light-dark(#eef3f8,#23303c);padding:.75rem;border-radius:6px}} #bar{{position:sticky;top:0;background:light-dark(#fff,#1b1b1b);padding:.5rem 0;border-bottom:1px solid #ddd}}
textarea{{width:100%;height:10rem;font-size:16px}} button{{font-size:1rem;min-height:44px;padding:.4rem .8rem}}
</style></head><body>
<h1>ブラインド評価シート（60本）</h1>
<p class="rule">{e(RULE_JA)}<br><small>{e(RULE)}</small><br>抜粋の西暦は [year] に伏せてあります。選んだ答えはこの端末に自動保存されます。</p>
<div id="bar">記入済み <b id="n">0</b>/60　<button id="mk">回答をテキストにする</button></div>
{cards}
<h2>回答（このテキストをコピーして返信してください）</h2><textarea id="out" readonly></textarea><p><button id="cp">コピー</button> <span id="msg"></span></p>
<script>
{{const K="blind-sheet-v1";let S={{}};try{{S=JSON.parse(localStorage.getItem(K)||"{{}}")}}catch(e){{}}
document.querySelectorAll("input[type=radio]:checked").forEach(r=>S[r.name]=r.value);
document.querySelectorAll("input[type=radio]").forEach(r=>{{if(S[r.name]===r.value)r.checked=true;
 r.addEventListener("change",()=>{{S[r.name]=r.value;try{{localStorage.setItem(K,JSON.stringify(S))}}catch(e){{}}cnt();}});}});
function cnt(){{document.getElementById("n").textContent=Object.keys(S).length;}}
function dump(){{const ids=[...document.querySelectorAll("section")].map(s=>s.id);
 document.getElementById("out").value=ids.map(i=>i+","+(S[i]||"")).join("\\n");document.getElementById("out").scrollIntoView();}}
document.getElementById("mk").addEventListener("click",dump);
document.getElementById("cp").addEventListener("click",async()=>{{dump();const m=document.getElementById("msg");
 try{{await navigator.clipboard.writeText(document.getElementById("out").value);m.textContent="コピーしました"}}catch(e){{m.textContent="長押しで選択してコピーしてください"}}}});
cnt();}}
</script>{HOT}</body></html>"""
open(f"{out}/sheet.html", "w").write(page)
print(len(items), "items written")
