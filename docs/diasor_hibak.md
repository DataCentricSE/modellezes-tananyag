# Diasor-hibajegyzék (Modellezés, VEMKFOM458M)

A jegyzet írásakor a Moodle-diasorok példáit újraszámoltuk (MATLAB, Python, független ellenőrző szkript).
Az alábbi eltéréseket találtuk. A jegyzetben mindenhol a helyes érték szerepel, a megoldás *Értelmezés* részében
zárójeles megjegyzéssel. Javasolt a diákat is javítani.

| # | Súlyosság | Téma (előadás) | A dián | Helyesen | Jegyzet helye |
|---|-----------|----------------|--------|----------|---------------|
| 1 | közepes | Leíró statisztika – szórás példa (10, 12, 14, 15, 17, 18, 18, 24) | eltérés-négyzetösszeg 126, szórás 4,2426 | 130, ill. 4,3095 (n−1); 4,0311 (n) | II. kötet, 2. fejezet, 2.1. feladat (`konyv/kotet2/02_eda.tex`) |
| 2 | közepes | Döntési fák – entrópia/Gini-nyereség (29+, 35−) | az A2 második ága `[8+,30−]` címkével | `[11+,2−]`, entrópia 0,62 | II. kötet, 6. fejezet, feladat (`konyv/kotet2/06_osztalyozas.tex`) |
| 3 | alacsony | AdaBoost – súlyfrissítés | normált súlyok 0,07 és 0,49 (kerekített 0,05 és 0,33 súlyokból) | a hibás minta súlya pontosan 0,5 | II. kötet, 6. fejezet (`06_osztalyozas.tex`) |
| 4 | alacsony | Megerősítéses tanulás – rácsvilág értékiteráció | −2,4 és −2,87 | −2,4375, ill. a (2,2) mezőn −2,875 (kerekítés) | II. kötet, 10. fejezet (`10_megerosito_tanulas.tex`) |

## Jelölési megjegyzés

- A dimenziócsökkentés diasora az adatmátrixot *M × N*-esnek írja (M minta, N változó), míg a többi diasor
  *n* mintát és *m* (vagy *p*) változót használ. A jegyzet az 5. fejezetben a diasor jelölését megtartja, és ezt a
  II. kötet jelöléstáblázata külön jelzi.
- A λ, α, ε jelek fejezetenként mást jelentenek (lásd a II. kötet jelöléstáblázatának „Többjelentésű jelek” részét).
