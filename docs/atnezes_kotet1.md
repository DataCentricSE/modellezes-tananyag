# Az I. kötet kritikai átnézése (2026-12-12)

Szempontok: **módszertan** (modellek, levezetések), **megoldások** (számok), **fogalmazás**.
Minden fejezetet és függeléket végigolvastunk; a zárt alakban számolható eredményeket kézzel, a szimulációs
eredményeket a könyv egyenleteiből újra felírt, független szkripttel (`ellenorzes/fuggetlen_kotet1.py`, SciPy, más
megoldókkal) számoltuk újra.

## Összefoglaló

- **Magas súlyosságú hiba (hibás modell, levezetés vagy végeredmény): nincs.** A példák és feladatok számai a
  független újraszámolással egyeznek (a Monte-Carlo és a kaotikus példák a szövegben jelzett módon csak statisztikusan).
- **Közepes: 13** – hibás vagy félrevezető indoklás, szám az *Értelmezés* részben, módszertani következetlenség.
- **Alacsony: 22** – pontatlan megfogalmazás, hiányzó adat, jelölés, tipográfia.

Minden tétel javítva (PR: „I. kötet: kritikai átnézés”).

## Közepes

| # | Hely | Hiba | Javítás |
|---|------|------|---------|
| K1 | 4. fej., 4.1. feladat, Értelmezés | „kétszer annyi biomassza” (0,46 → 0,60 g/(l·h)) | 30 %-kal több |
| K2 | 12. fej., 12.3. feladat, Értelmezés | valódi rugóállandóval a lépésköz „ns nagyságrendű” | t_c ≈ 7,5 µs, Δt ≈ 0,4 µs (tized mikroszekundum) |
| K3 | 15. fej., 15.1. példa, Értelmezés | a Hatta-szám „a reakciózóna és a film vastagságának aránya” (fordítva) | Ha = filmvastagság / reakciózóna-vastagság |
| K4 | 14. fej., 14.4. feladat, Értelmezés | hibás indoklás (a „sok fiatal elem többet ad”) | az élettartamok szórása rontja az átlagot; azonos átlagnál Higbie 2/√π-szeres |
| K5 | 18. fej., 18.3. példa, Értelmezés | „a többi esetben gyorsulva nő” | az elején gyorsabban nő (kezdeti sebesség 3/τ, ill. nagyobb) |
| K6 | 9. fej., 9.2. feladat, Értelmezés | elemenkénti ütközésszám „≈ 2 ln(100)/a” | 2g/N ≈ 4 ln(100)/a (= 18,4) |
| K7 | 6. fej., 6.2. szakasz | hibás indoklás: „a koncentráció a felület közelében kicsi a reakcióhoz képest” | rövid időn az összes fogyás elhanyagolható a fluxushoz képest |
| K8 | 6. fej., 6.4. példa | a közölt j/j_c = 0,9144 és 0,8267 rácsfüggő (0,1 L_c rács) | megjegyzés: rácsfüggetlen 0,920 és 0,832 (–0,6 %) |
| K9 | 16. fej., kevert reaktor ↔ buborékoszlop | ~1 mm-es buborékra a két reaktor más β_L-korrelációt használ; az összevetés nem azonos alapú | megjegyzés + szám: azonos (merev) korrelációval a kevert reaktor 13,7 m³ (> 12 m³) |
| K10 | 3. fej., enzim dimenziótlanítás | a (3.x) egyenlet 2. sorában ε mindkét oldalon (azonosság), nem látszik a szingulárisan perturbált alak | τ = k₁c_E⁰t-vel: ds/dτ = –se + κ₂[es]; ε d[es]/dτ = se – κ_M[es] |
| K11 | 20. fej., momentummódszer | „a modell 12-ről 9 egyenletre redukálódott” (a 12 nem következik semmiből) | végtelen sok láncegyenlet helyett 9 egyenlet |
| K12 | 9. fej., 9.2. szakasz | a „Monte-Carlo” nevet Neumannnak tulajdonítja; „Manhattan-terv, 1946” | a nevet N. Metropolis javasolta; Ulam és Neumann, Los Alamos, 1946–47 |
| K13 | Jelölések | a jelöléstáblázat csak a 3. fejezet jeleit tartalmazta; H három jelentéssel (2., 14., 16. fej.) | teljes jelöléstáblázat a többjelentésű jelekkel; megjegyzés a 16. fejezetben |

## Alacsony

| # | Hely | Hiba / javítás |
|---|------|----------------|
| L1 | 1. fej., 1.2. feladat | „a két időállandó összegződik, ezért kétszer annyi ideig” → pontosabb megfogalmazás |
| L2 | 1. fej., 1.4. példa | „a csúcs előtt a lépésszám hasonló” → az explicit megoldó ott is néhányszor több lépést tesz |
| L3 | 2. fej., 2.1. példa, összefoglalás | „a tömeget kell választani” → célszerű |
| L4 | 2. fej., 2.4. feladat | nyelvtan („paramétereit … kell alkalmazni”) |
| L5 | 3. fej. | „móltömegre vetített anyagmennyiség” → az összes anyagmennyiség (1:1 sztöchiometria) |
| L6 | 3. fej. | „egy későbbi fejezet” → hivatkozás a 7. fejezetre |
| L7 | 4. fej., 4.3. feladat | „két üzemi stacionárius állapot” ↔ megoldás → a kérdés átfogalmazva (bistabilitás) |
| L8 | 4. fej. | Y_{S/X1}, Y_{X1/X2} nem volt definiálva |
| L9 | 5. fej. | a bifurkáció definíciója (jelenség ↔ bifurkációs pont) |
| L10 | 5. fej. | szóköz a lábjegyzetjel előtt; „stabilis” → stabil |
| L11 | 7. fej., 7.3. példa | hiányzó adat (V = 3 m³) |
| L12 | 7. fej. | „Peclet” → „Péclet” (egységesen) |
| L13 | 8. fej., 8.5. feladat | megjegyzés: a 8.3. példa 0,2855-ös értéke más véletlenszám-sorozatból származik |
| L14 | 9. fej. | ν kétféle jelentéssel (elemtérfogat és ütközési frekvencia) → a térfogat jele v |
| L15 | 10. fej. | kimenet címkéje „k” → „beta”; előjel (–dN_B/dt) |
| L16 | 11. fej. | Z = T_Y ∪ T_X → direkt szorzat; ψ → n jelölésváltás megemlítve |
| L17 | 12. fej., 12.2. feladat | a 86 µm-es összevetés más becsapódási sebességhez tartozik → pontosítva |
| L18 | 13. fej. | „2598,8” szedése; Savage és Jeffrey évszáma (1981); CFD-DEM cellaméret (3–10 szemcseátmérő) |
| L19 | 14. fej., 14.2. példa | a kimenetben k_L, a szövegben β → jelölve |
| L20 | 17. fej. | a 17.2. példa hiányzó adatai (c_pS, kezdeti hőmérséklet); a folyamatos üzem forrástagja egyszerűsítve; „szűkül” számszerűsítve |
| L21 | 19. fej., 19.1. példa | hiányzó c_A értékek; 20. fej. 20.3. feladat: a láncátadás hatásának pontosítása |
| L22 | 21. fej. | „vízgáz-reakció” ↔ „fordított vízgáz-reakció” következetlen használata → egységesítve |

## Tördelés

- A tartalomjegyzékben a kétjegyű fejezetszám ráfutott a címre („17.Szilárd…”) → szélesebb számmező (mindkét kötet).
- Előszó: utalás a II. kötetre.

## Ami nem változott (ellenőrizve, rendben)

A mérlegegyenletek és levezetések (2., 3., 6., 10., 11., 14., 15., 18–20. fejezet) lépésenként ellenőrizve; a kinetikai
állandók (20., 21. fejezet) és az anyagmérlegek (16., 17., 19., 21. fejezet) záródnak. A véletlenszámoktól függő
(8., 9. fejezet) és a kaotikus (5. fejezet) eredmények megoldónként eltérhetnek – ezt a szöveg jelzi.
