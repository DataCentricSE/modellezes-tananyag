# Modellezés (VEMKFOM458M) – könyvszerű tananyag

A Pannon Egyetem *Modellezés* tárgyának önállóan tanulható jegyzete:
elmélet, kidolgozott példák, megoldott feladatok. A könyvben a **MATLAB**-kódok
és azok eredményei szerepelnek; ugyanezek a gyakorlatok **Python**-notebookként
(Jupyter) ebben a repóban érhetők el, azonos eredményekkel.

## Szerkezet

| Mappa | Tartalom |
|---|---|
| `main.tex` | az I. kötet (mechanisztikus modellezés) fő fájlja (Overleafen az alapértelmezett fő dokumentum) |
| `kotet2.tex` | a II. kötet (adatvezérelt modellezés és mesterséges intelligencia) fő fájlja – Overleafen a *Menu → Main document* beállítással fordítható |
| `adatok/` | a II. kötet adatsorai (debutanizer, desztillációs torony, kombinált ciklusú erőmű) |
| `konyv/` | LaTeX forrás (`preambulum.tex`, `fejezetek/`, `abrak/` – az ábrákat a MATLAB-szkriptek készítik, MATLAB-ban futtatva; a CI Octave-val csak ellenőriz, az ábrákat nem írja felül) |
| `python/` | fejezetenként `NN_nev.ipynb` (példák, ábrák) és `NN_nev_exercises.ipynb` (feladatok); a `.py` fájlok a notebookok jupytext-párjai |
| `matlab/chNN/` | fejezetenként `fejezetNN_peldak.m`, `fejezetNN_feladatok.m` és a függvényfájlok |
| `matlab/k2/chNN/`, `python/k2/` | a II. kötet kódjai: fejezetenként `fejezetNN_peldak.m` (a feladatok ellenőrző számításai a végén) és a notebookok |
| `docs/` | tervezési dokumentumok (fejezetszerkezet, leltár), diasor-hibajegyzék (`docs/diasor_hibak.md`), az I. és a II. kötet kritikai átnézése (`docs/atnezes_kotet1.md`, `docs/atnezes_kotet2.md`) |
| `ellenorzes/` | független újraszámoló szkriptek: I. kötet (`fuggetlen_kotet1.py`, SciPy), II. kötet (`fuggetlen_kotet2.py`, scikit-learn és SciPy) |

A fájlnevek a nyomtatott fejezetszámmal kezdődnek (pl. `03_…` ↔ 3. fejezet).

## Fordítás és futtatás

```bash
pip install -r requirements.txt
cd matlab/ch03 && matlab -batch fejezet03_peldak    # eredmények + ábrák → konyv/abrak (vagy: octave --eval fejezet03_peldak)
cd ../.. && latexmk -pdf main.tex
cd python && jupyter nbconvert --to notebook --execute --inplace 03_redukalt_modellek.ipynb   # Python-változat
```

A notebookot a `.py` párjából lehet újragenerálni: `jupytext --to ipynb python/03_redukalt_modellek.py`.
A könyvben szereplő MATLAB-részletek a szkriptek `% <<név>>` … `% <<név_vege>>` jelölései
közül, a függvények teljes egészükben kerülnek be, így a könyv és a kód nem térhet el egymástól.

Minden push után a GitHub Action lefuttatja a notebookokat és a MATLAB-szkripteket (Octave-val),
lefordítja a könyvet, és a PDF-et artefaktként elérhetővé teszi.

## Állapot

- [x] Leltár a Moodle-anyagokról, fejezetszerkezet-javaslat (`docs/szerkezet.md`)
- [x] Mintafejezet: 3. Részletes és redukált modellek
- [x] I. kötet: 21 fejezet és két függelék
- [x] II. kötet: 10 fejezet (MI a modellezésben, EDA, adatelőkészítés, regresszió, PCA/PCR/PLS, osztályozás,
      klaszterezés, neurális hálók, idősorok, megerősítéses tanulás)

## Források

A tananyag dr. Németh Sándor előadásai, a *Kémiai technológiai rendszerek hierarchikus
modellezése* kézirat (dr. Szeifert Ferenc, dr. Németh Sándor) és a gyakorlati blokkok
anyagai alapján készül. Az eredeti fájlok nem részei a repónak.
