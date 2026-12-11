# Modellezés (VEMKFOM458M) – könyvszerű tananyag

A Pannon Egyetem *Modellezés* tárgyának önállóan tanulható jegyzete:
elmélet, kidolgozott példák, megoldott feladatok, valamint fejezetenkénti
gyakorlatok **Python** (Jupyter) és **MATLAB** nyelven. A két nyelv
ugyanazokat a számokat adja, mint amelyek a könyvben szerepelnek.

## Szerkezet

| Mappa | Tartalom |
|---|---|
| `konyv/` | LaTeX forrás (`main.tex`, `preambulum.tex`, `fejezetek/`, `abrak/`) |
| `python/` | fejezetenként `NN_nev.ipynb` (példák, ábrák) és `NN_nev_exercises.ipynb` (feladatok); a `.py` fájlok a notebookok jupytext-párjai |
| `matlab/chNN/` | fejezetenként `fejezetNN_peldak.m`, `fejezetNN_feladatok.m` és a függvényfájlok |
| `docs/` | tervezési dokumentumok (fejezetszerkezet, leltár) |

A fájlnevek a nyomtatott fejezetszámmal kezdődnek (pl. `03_…` ↔ 3. fejezet).

## Fordítás és futtatás

```bash
pip install -r requirements.txt
cd python && jupyter nbconvert --to notebook --execute --inplace 03_redukalt_modellek.ipynb   # ábrák → konyv/abrak
cd ../matlab/ch03 && matlab -batch fejezet03_peldak    # vagy: octave --eval fejezet03_peldak
cd ../../konyv && latexmk -pdf main.tex
```

A notebookot a `.py` párjából lehet újragenerálni: `jupytext --to ipynb python/03_redukalt_modellek.py`.
A könyvben szereplő Python-részletek a `.py` fájlok `# <<név>>` … `# <<név_vege>>` jelölései
közül kerülnek be, így a könyv és a kód nem térhet el egymástól.

Minden push után a GitHub Action lefuttatja a notebookokat és a MATLAB-szkripteket (Octave-val),
lefordítja a könyvet, és a PDF-et artefaktként elérhetővé teszi.

## Állapot

- [x] Leltár a Moodle-anyagokról, fejezetszerkezet-javaslat (`docs/szerkezet.md`)
- [x] Mintafejezet: 3. Részletes és redukált modellek
- [ ] A többi fejezet a jóváhagyott szerkezet szerint

## Források

A tananyag dr. Németh Sándor előadásai, a *Kémiai technológiai rendszerek hierarchikus
modellezése* kézirat (dr. Szeifert Ferenc, dr. Németh Sándor) és a gyakorlati blokkok
anyagai alapján készül. Az eredeti fájlok nem részei a repónak.
