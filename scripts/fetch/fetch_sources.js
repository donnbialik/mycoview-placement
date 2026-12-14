/*
 * Fetch a genus's ITS source data from GenBank, iNaturalist and UNITE.
 *
 * Why a browser script: the machines that build reference sets have no direct network
 * access to these three services, but a browser tab does. Run each part in a tab whose
 * page is on that service's own site, so the requests are same-origin:
 *
 *   GenBank:  open https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?retmode=json
 *             paste this file, then:  out = await fetchGenBank("Megacollybia")
 *   iNat:     same tab works (the iNat API allows cross-origin requests):
 *             out2 = await fetchINat(63285)        // iNat taxon id of the genus
 *   UNITE:    open https://unite.ut.ee/ , paste this file, then:
 *             id = await uniteTaxonId("Megacollybia");  u = await fetchUNITE("Megacollybia", id)
 *
 * Save {genbank: out, inat: out2, inat_taxon: 63285} as genbank_inat.json and u as
 * unite.json (for example with copy(JSON.stringify(...)) in the console), then run
 * scripts/pack_raw_snapshot.py. Check the counts against the services' own pages.
 *
 * What is kept: the public record fields the reference-set builder reads. Not kept:
 * iNaturalist observer logins and coordinates (the place is the observer's own place text).
 *
 * Data terms: NCBI asks for at most 3 requests a second without an API key (this script
 * waits 400 ms between requests); iNaturalist asks for about 1 a second (1100 ms here);
 * UNITE pages are fetched one at a time.
 */

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

// ------------------------------------------------------------------ GenBank (NCBI E-utilities)
async function fetchGenBank(genus, organismTerm = "") {
  // organismTerm: optional Entrez organism clause for genera whose members are filed under
  // more than one NCBI genus, e.g. "(Panaeolus[Organism] OR Galeropsis[Organism])".
  const E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/";
  const term = `${organismTerm || genus + "[Organism]"} AND (ITS OR "internal transcribed spacer" OR 5.8S)`;
  const search = async (t) => {
    const r = await fetch(`${E}esearch.fcgi?db=nucleotide&retmode=json&retmax=10000&term=${encodeURIComponent(t)}`);
    return (await r.json()).esearchresult.idlist;
  };
  const ids = await search(term);
  await sleep(400);
  const typeIds = new Set(await search(`(${term}) AND sequence_from_type[Filter]`));
  const out = [];
  for (let i = 0; i < ids.length; i += 100) {
    await sleep(400);
    const r = await fetch(`${E}efetch.fcgi?db=nucleotide&rettype=gb&retmode=xml&id=${ids.slice(i, i + 100).join(",")}`);
    const xml = new DOMParser().parseFromString(await r.text(), "text/xml");
    for (const s of xml.querySelectorAll("GBSeq")) {
      const txt = (sel) => (s.querySelector(sel)?.textContent || "").trim();
      const quals = {};
      for (const f of s.querySelectorAll("GBFeature")) {
        if ((f.querySelector("GBFeature_key")?.textContent || "") !== "source") continue;
        for (const q of f.querySelectorAll("GBQualifier")) {
          const k = q.querySelector("GBQualifier_name")?.textContent;
          const v = q.querySelector("GBQualifier_value")?.textContent || "";
          if (k) quals[k] = quals[k] ? quals[k] + "; " + v : v;
        }
      }
      const refs = [...s.querySelectorAll("GBReference")].map((ref) => {
        const g = (sel) => (ref.querySelector(sel)?.textContent || "").trim();
        return `${g("GBReference_title")} | ${g("GBReference_journal")} | ${g("GBReference_pubmed")} | `;
      });
      const gi = [...s.querySelectorAll("GBSeqid")].map((x) => x.textContent).find((x) => x.startsWith("gi|"));
      out.push({
        acc: txt("GBSeq_accession-version"), gi: gi ? gi.slice(3) : "",
        def: txt("GBSeq_definition"), org: txt("GBSeq_organism"),
        voucher: quals.specimen_voucher || "", isolate: quals.isolate || "", strain: quals.strain || "",
        culture: quals.culture_collection || "", type_material: quals.type_material || "",
        country: quals.geo_loc_name || quals.country || "", collected_by: quals.collected_by || "",
        identified_by: quals.identified_by || "", collection_date: quals.collection_date || "",
        note: quals.note || "", refs: refs.join(" || "), seq: txt("GBSeq_sequence").toUpperCase(),
        ncbi_type_filter: "",
      });
    }
  }
  // flag records NCBI lists as sequence_from_type (matched by GI)
  for (const g of out) if (typeIds.has(g.gi)) g.ncbi_type_filter = "yes";
  console.log(`GenBank: ${ids.length} ids, ${out.length} records, ${typeIds.size} from type`);
  return out;
}

// ------------------------------------------------------------------ GenBank, every locus
// For multi-locus trees: every nucleotide record of the genus up to maxLen bp (whole-genome
// contigs are longer and left out), with each record's features (key, gene, product, note,
// location) so scripts/multilocus/classify_loci.py can say which loci a record holds.
//   all = await fetchGenBankAllLoci("(Panaeolus[Organism] OR Galeropsis[Organism])")
async function fetchGenBankAllLoci(organismTerm, maxLen = 12000) {
  const E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/";
  const term = `${organismTerm} AND 100:${maxLen}[SLEN]`;
  const search = async (t) => {
    const r = await fetch(`${E}esearch.fcgi?db=nucleotide&retmode=json&retmax=10000&term=${encodeURIComponent(t)}`);
    return (await r.json()).esearchresult.idlist;
  };
  const ids = await search(term);
  await sleep(400);
  const typeIds = new Set(await search(`(${term}) AND sequence_from_type[Filter]`));
  const out = [];
  for (let i = 0; i < ids.length; i += 100) {
    await sleep(400);
    const r = await fetch(`${E}efetch.fcgi?db=nucleotide&rettype=gb&retmode=xml&id=${ids.slice(i, i + 100).join(",")}`);
    const xml = new DOMParser().parseFromString(await r.text(), "text/xml");
    for (const s of xml.querySelectorAll("GBSeq")) {
      const txt = (sel) => (s.querySelector(sel)?.textContent || "").trim();
      const quals = {};
      const features = [];
      for (const f of s.querySelectorAll("GBFeature")) {
        const key = f.querySelector("GBFeature_key")?.textContent || "";
        const q = {};
        for (const x of f.querySelectorAll("GBQualifier")) {
          const k = x.querySelector("GBQualifier_name")?.textContent;
          const v = x.querySelector("GBQualifier_value")?.textContent || "";
          if (k) q[k] = q[k] ? q[k] + "; " + v : v;
        }
        if (key === "source") { Object.assign(quals, q); continue; }
        features.push({ key, loc: f.querySelector("GBFeature_location")?.textContent || "",
                        gene: q.gene || "", product: q.product || "", note: q.note || "" });
      }
      const refs = [...s.querySelectorAll("GBReference")].map((ref) => {
        const g = (sel) => (ref.querySelector(sel)?.textContent || "").trim();
        return `${g("GBReference_title")} | ${g("GBReference_journal")} | ${g("GBReference_pubmed")} | `;
      });
      const gi = [...s.querySelectorAll("GBSeqid")].map((x) => x.textContent).find((x) => x.startsWith("gi|"));
      out.push({
        acc: txt("GBSeq_accession-version"), gi: gi ? gi.slice(3) : "",
        def: txt("GBSeq_definition"), org: txt("GBSeq_organism"), moltype: txt("GBSeq_moltype"),
        keywords: [...s.querySelectorAll("GBKeyword")].map((k) => k.textContent).join("; "),
        voucher: quals.specimen_voucher || "", isolate: quals.isolate || "", strain: quals.strain || "",
        culture: quals.culture_collection || "", type_material: quals.type_material || "",
        country: quals.geo_loc_name || quals.country || "", collected_by: quals.collected_by || "",
        identified_by: quals.identified_by || "", collection_date: quals.collection_date || "",
        note: quals.note || "", refs: refs.join(" || "), features,
        seq: txt("GBSeq_sequence").toUpperCase(), ncbi_type_filter: typeIds.has(gi ? gi.slice(3) : "") ? "yes" : "",
      });
    }
  }
  console.log(`GenBank all loci: ${ids.length} ids, ${out.length} records, ${typeIds.size} from type`);
  return out;
}

// ------------------------------------------------------------------ iNaturalist (API v1)
async function fetchINat(taxonId, field = "DNA Barcode ITS") {
  const out = [];
  let idAbove = 0;
  for (;;) {
    const u = `https://api.inaturalist.org/v1/observations?taxon_id=${taxonId}` +
      `&field:${encodeURIComponent(field)}=&per_page=200&order_by=id&order=asc&id_above=${idAbove}`;
    const page = await (await fetch(u)).json();
    if (!page.results.length) break;
    for (const o of page.results) {
      const fields = {};
      for (const ofv of o.ofvs || []) {
        const v = ofv.value ?? "";
        // sequence fields hold DNA; mark them so the packer can index them
        fields[ofv.name] = /DNA Barcode|Sequence Variant/.test(ofv.name) && /^[ACGTRYKMSWBDHVN\s-]{50,}$/i.test(v)
          ? { seq: v.replace(/\s+/g, "").toUpperCase() } : v;
      }
      const its = fields[field];
      if (!its || !its.seq) continue;
      delete fields[field];
      out.push({
        id: o.id, taxon: o.taxon?.name || "", rank: o.taxon?.rank || "", quality: o.quality_grade,
        license: o.license_code || "", observed_on: o.observed_on || "", place: o.place_guess || "",
        n_ids: (o.identifications || []).length, fields, its: its.seq,
      });
    }
    idAbove = page.results[page.results.length - 1].id;
    await sleep(1100);
  }
  console.log(`iNat: ${out.length} observations with ${field}`);
  return out;
}

// ------------------------------------------------------------------ UNITE (species hypotheses, 1.5%)
async function uniteTaxonId(genus) {
  const body = new URLSearchParams({ field: "taxon_name_seq", taxon_name_seq: genus });
  const r = await fetch("https://unite.ut.ee/tree_fetcher_taxonnode.php", { method: "POST", body });
  const t = await r.text();
  const m = t.match(/\b(\d{5,7})\b/);
  return m ? m[1] : null;
}

async function fetchUNITE(genus, taxonId, version = 10) {
  const base = "https://unite.ut.ee/";
  const shs = new Map();
  for (let page = 1; page < 50; page++) {
    const u = `${base}show_sh_search_results.php?version=${version}&threshold=5&is_singleton=1&is_true_singleton=on` +
      `&taxon_name=${encodeURIComponent(genus)}&taxon_id=${taxonId}&parent_taxon=on&accno=&page=${page}`;
    const doc = new DOMParser().parseFromString(await (await fetch(u)).text(), "text/html");
    const found = [...doc.querySelectorAll("a[href*='bl_forw_sh.php?sh_name=']")]
      .map((a) => new URL(a.getAttribute("href"), base).searchParams.get("sh_name"));
    const fresh = found.filter((s) => !shs.has(s));
    if (!fresh.length) break;
    fresh.forEach((s) => shs.set(s, null));
    await sleep(300);
  }
  const out = [];
  for (const sh of shs.keys()) {
    const doc = new DOMParser().parseFromString(
      await (await fetch(`${base}bl_forw_sh.php?sh_name=${sh}`)).text(), "text/html");
    const text = doc.body.textContent.replace(/\s+/g, " ");
    const grab = (re) => (text.match(re) || [, ""])[1].trim();
    const reps = [];
    for (const tr of doc.querySelectorAll("tr")) {
      const td = [...tr.querySelectorAll("td")].map((x) => x.textContent.trim());
      if (td.length < 13 || !/^[A-Z]{1,3}_?\d+/.test(td[0])) continue;
      const m = td[0].match(/^(\S+?)(?:\((\d+)\))?$/);
      reps.push({ acc: m[1], count: m[2] ? +m[2] : 1, unite_name: td[1], insd_name: td[2], area: td[5],
                  seq: (td[12] || "").replace(/[^ACGTRYKMSWBDHVN]/gi, "").toUpperCase() });
    }
    out.push({ sh, name: grab(/\}\s*\);\s*\}\s*(.+?) \(DOI: [^)]*\) \| SH/), dist: "1.5",
               n: +(grab(/No\. of sequences in SH:\s*(\d+)/) || reps.length),
               ref: grab(/(?:Reference|Representative) sequence:\s*([A-Z]{1,3}_?\d+)/), chosen: grab(/Chosen by:\s*(.+?)\s+Date:/),
               reps });
    await sleep(300);
  }
  console.log(`UNITE: ${out.length} species hypotheses, ${out.reduce((n, s) => n + s.reps.length, 0)} members`);
  return out;
}
