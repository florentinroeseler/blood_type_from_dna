#!/usr/bin/env python3
"""
Blutgruppen-Bestimmung aus 23andMe-Rohdaten
============================================
Ermittelt ABO-Blutgruppe und Rhesus-Faktor anhand bekannter SNPs.
Unterstützt Nukleotid- und Indel-Kodierung (I/D).

Wichtiger Hinweis: Genetische Blutgruppenbestimmung ist eine Schätzung
und kein Ersatz für einen medizinischen Bluttest.
"""

import sys
from collections import Counter
from pathlib import Path


# ── SNP-Definitionen ──────────────────────────────────────────────────────────
#
# PRIMÄRE MARKER (ABO-Gen, Chromosom 9):
#   rs8176719  c.261delG       → O-Allel-Marker  (I=intakt, D=Deletion/O)
#   rs8176746  p.Leu266Met     → A/B Unterscheidung (TT=A, CC=B, CT=AB)
#   rs8176747  p.Gly268Ala     → A/B Bestätigung  (GG=A, CC=B, CG=AB)
#
# BACKUP-MARKER (ABO-Haplotyp-Tags, Chromosom 9):
#   rs507666   intronisch      → A-Allel-Tag (A=A-Haplotyp, G=nicht-A)
#   rs505922   intronisch      → ABO-Haplotyp (C=O/B-assoziiert, T=A-assoziiert)
#
# Quellen: Yamamoto 1990, Möller 2001, Westman 2015 (rs507666/rs505922 LD-Analyse)
#
# RHESUS:
#   rs590787   RHD 1227A>G    → AA=Rh-, AG/GG=Rh+

BACKUP_SNP_INFO = {
    "rs507666": {
        "desc": "ABO intron (A-Haplotyp-Tag)",
        # Starkes LD mit A-Allel: rs507666 A-Allel ist mit A-Blutgruppe assoziiert
        # AA → wahrscheinlich A/A oder A/O
        # AG → A oder heterozygot
        # GG → eher nicht-A (B oder O)
        "AA": "A",
        "AG": "A",  # A dominant, aber schwächer
        "GA": "A",
        "GG": "B_or_O",
    },
    "rs505922": {
        "desc": "ABO intron (O/B-Haplotyp-Tag)",
        # CC → O oder B assoziiert
        # CT → gemischt
        # TT → A assoziiert
        "TT": "A",
        "CT": "mixed",
        "TC": "mixed",
        "CC": "B_or_O",
    },
}


# ── Datei einlesen ────────────────────────────────────────────────────────────

def parse_23andme(filepath: str) -> dict[str, str]:
    snp_data = {}
    path = Path(filepath)
    if not path.exists():
        print(f"❌ Datei nicht gefunden: {filepath}")
        sys.exit(1)
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                continue
            snp_data[parts[0]] = parts[3].upper()
    return snp_data


# ── Klassifikatoren ───────────────────────────────────────────────────────────

def classify_rs8176719(gt):
    """O-Allel-Marker: II/GG=kein O, DD/--=O/O, ID/G-=ein O"""
    if gt is None: return "unknown"
    if gt in ("DD", "--"):       return "O/O"
    if gt in ("II", "GG"):      return "X/X"
    if gt in ("ID", "DI", "G-", "-G"): return "O/X"
    return "unknown"

def classify_rs8176746(gt):
    """Primär A/B: TT=A, CC=B, CT=AB"""
    if gt is None or gt in ("--", "NN"): return "no-call"
    if gt == "TT": return "A"
    if gt == "CC": return "B"
    if gt in ("CT", "TC"): return "AB"
    return "unknown"

def classify_rs8176747(gt):
    """Backup A/B: GG=A, CC=B, CG=AB"""
    if gt is None or gt in ("--", "NN"): return "no-call"
    if gt == "GG": return "A"
    if gt == "CC": return "B"
    if gt in ("CG", "GC"): return "AB"
    return "unknown"

def classify_rs507666(gt):
    """A-Haplotyp-Tag: AA/AG=A-assoziiert, GG=eher B/O"""
    if gt is None or gt in ("--", "NN"): return "no-call"
    result = BACKUP_SNP_INFO["rs507666"].get(gt)
    if result == "A":      return "A"
    if result == "B_or_O": return "B_or_O"
    return "unknown"

def classify_rs505922(gt):
    """O/B-Haplotyp-Tag: TT=A-assoziiert, CC=B/O-assoziiert"""
    if gt is None or gt in ("--", "NN"): return "no-call"
    result = BACKUP_SNP_INFO["rs505922"].get(gt)
    if result == "A":      return "A"
    if result == "B_or_O": return "B_or_O"
    if result == "mixed":  return "mixed"
    return "unknown"


# ── ABO-Hauptlogik ────────────────────────────────────────────────────────────

def determine_abo(snp_data: dict[str, str]) -> tuple[str, list[str], int]:
    """
    Gibt (Blutgruppe, Notizen, Konfidenz 0-100) zurück.
    """
    notes = []

    raw = {k: snp_data.get(k) for k in
           ("rs8176719", "rs8176746", "rs8176747", "rs507666", "rs505922")}

    o_st  = classify_rs8176719(raw["rs8176719"])
    ab1   = classify_rs8176746(raw["rs8176746"])
    ab2   = classify_rs8176747(raw["rs8176747"])
    bk1   = classify_rs507666(raw["rs507666"])
    bk2   = classify_rs505922(raw["rs505922"])

    def fmt(rsid, label, rawval, call):
        tag = f"[{'primär' if rsid in ('rs8176719','rs8176746','rs8176747') else 'backup'}]"
        rv  = rawval if rawval else "–"
        notes.append(f"  {rsid}  {tag:<10} {label:<30} {rv:<8} → {call}")

    fmt("rs8176719", "O-Allel-Marker",    raw["rs8176719"], o_st)
    fmt("rs8176746", "A/B-Marker 1",      raw["rs8176746"], ab1)
    fmt("rs8176747", "A/B-Marker 2",      raw["rs8176747"], ab2)
    fmt("rs507666",  "A-Haplotyp-Tag",    raw["rs507666"],  bk1)
    fmt("rs505922",  "O/B-Haplotyp-Tag",  raw["rs505922"],  bk2)

    # ── Schritt 1: O/O → Blutgruppe 0 ──
    if o_st == "O/O":
        return "0", notes, 90

    # ── Schritt 2: Primärmarker ──
    primary_calls = [c for c in (ab1, ab2) if c not in ("no-call", "unknown")]
    if primary_calls:
        vote = Counter(primary_calls).most_common(1)[0][0]
        conf = 90 if len(primary_calls) == 2 else 75
        if vote == "AB":
            return "AB", notes, conf
        if o_st == "O/X":
            return f"{vote}/O  (ein {vote}-Allel, ein O-Allel)", notes, conf
        return f"{vote}", notes, conf

    # ── Schritt 3: Backup-Marker (primäre no-call) ──
    backup_calls = []
    if bk1 == "A":           backup_calls.append("A")
    if bk1 == "B_or_O":      backup_calls.append("B_or_O")
    if bk2 == "A":           backup_calls.append("A")
    if bk2 == "B_or_O":      backup_calls.append("B_or_O")

    a_votes     = backup_calls.count("A")
    b_o_votes   = backup_calls.count("B_or_O")

    if a_votes > 0 and b_o_votes == 0:
        # Beide Backup-Marker zeigen A
        conf = 65 if a_votes == 2 else 50
        if o_st == "O/X":
            return "A/O  (Backup-Marker: A-Haplotyp, ein O-Allel)", notes, conf
        if o_st == "X/X":
            return "A  (Backup-Marker: A-Haplotyp, kein O-Allel)", notes, conf
        return "A  (Backup-Marker: A-Haplotyp)", notes, conf

    if b_o_votes > 0 and a_votes == 0:
        conf = 45  # B und O lassen sich per Backup nicht trennen
        if o_st == "O/X":
            return "B/O oder 0  (Backup-Marker: B/O-Haplotyp, ein O-Allel)", notes, conf
        if o_st == "X/X":
            return "B  (Backup-Marker: B/O-Haplotyp, kein O-Allel)", notes, conf
        return "B oder 0  (Backup-Marker: B/O-Haplotyp)", notes, conf

    if a_votes > 0 and b_o_votes > 0:
        return "A oder B  (Backup-Marker widersprüchlich)", notes, 30

    # ── Schritt 4: Nur O-Marker ──
    if o_st == "X/X":
        return "A oder B  (kein O-Allel, A/B nicht bestimmbar)", notes, 20
    if o_st == "O/X":
        return "A/O oder B/O  (ein O-Allel, A/B nicht bestimmbar)", notes, 20

    return "Unbekannt  (keine verwertbaren SNP-Daten)", notes, 0


def determine_rh(snp_data):
    gt = snp_data.get("rs590787")
    if gt is None:
        return "Unbekannt", "–", 0
    mapping = {"AA": "Rh-negativ", "AG": "Rh-positiv", "GA": "Rh-positiv", "GG": "Rh-positiv"}
    label = mapping.get(gt, f"Unbekannt ({gt})")
    conf  = 90 if gt in mapping else 0
    return label, gt, conf


# ── Ausgabe ───────────────────────────────────────────────────────────────────

def conf_bar(c: int) -> str:
    filled = round(c / 10)
    return "█" * filled + "░" * (10 - filled) + f"  {c}%"

def print_result(abo, abo_notes, abo_conf, rh, rh_raw, rh_conf):
    rh_sym  = "+" if "positiv" in rh else ("-" if "negativ" in rh else "?")
    short   = abo.split()[0].rstrip("/")

    print("\n" + "=" * 62)
    print("  🧬  Blutgruppen-Analyse aus 23andMe-Rohdaten")
    print("=" * 62)

    print(f"\n  ABO-Blutgruppe  :  {abo}")
    print(f"  Konfidenz ABO   :  {conf_bar(abo_conf)}")
    print(f"\n  Rhesus-Faktor   :  {rh}  ({rh_sym})")
    print(f"  Konfidenz Rh    :  {conf_bar(rh_conf)}")

    if "Unbekannt" not in abo and short:
        print(f"\n  ➜   Wahrscheinlichste Blutgruppe:  {short}{rh_sym}")

    print("\n── Alle SNP-Werte " + "─" * 44)
    print(f"  {'rsid':<12} {'Typ':<12} {'Bedeutung':<30} {'Roh':<8}   Auswertung")
    print("  " + "─" * 58)
    for note in abo_notes:
        print(note)
    print(f"  rs590787   [primär]    RHD Rhesus-D-Faktor            "
          f"{rh_raw:<8} → {rh}")

    print("\n── Konfidenz-Legende " + "─" * 41)
    print("  90 %+  Sehr sicher   (direkte kausale Variante)")
    print("  65–89% Wahrscheinlich (primärer Marker verfügbar)")
    print("  40–64% Möglich       (Backup-Haplotyp-Tags)")
    print("   <40%  Unsicher      (wenig Daten)")

    print("\n── Hinweis " + "─" * 51)
    print("  Genetische Blutgruppenbestimmung ist KEIN medizinischer")
    print("  Befund. Für klinische Zwecke immer einen Bluttest machen.")
    print("=" * 62 + "\n")


# ── Hauptprogramm ─────────────────────────────────────────────────────────────

def main():
    if len(sys.argv) < 2:
        print("Verwendung: python blutgruppe_23andme.py <datei.txt>")
        sys.exit(1)

    filepath = sys.argv[1]
    print(f"📂 Lese Datei: {filepath}")
    snp_data = parse_23andme(filepath)
    print(f"✅ {len(snp_data):,} SNPs geladen.")

    abo, abo_notes, abo_conf = determine_abo(snp_data)
    rh,  rh_raw,   rh_conf  = determine_rh(snp_data)
    print_result(abo, abo_notes, abo_conf, rh, rh_raw, rh_conf)

if __name__ == "__main__":
    main()