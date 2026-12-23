# F8a R2.1 — Minimalna poprawka Etapu 3 oraz weryfikator certyfikatu złożonego (2048 korzeni)

> **Status:** **KANDYDAT DO NIEZALEŻNEGO AUDYTU (przed uruchomieniem wielogodzinnego replayu korzeni `1939..2047`)**
>
> - **Certyfikat złożony (cel):**
>   - **Korzenie `0..1938` (1939 korzeni):** zamrożony **F8a R2** (`reviews/paper1/final_review_20261222/F8a_R2_checkpoint`, wyniki Sesji 1 w `reviews/paper1/final_review_20261222/F8a_R2_replay_AG_session01`, lokalny stan `run-01/state`, `run_id = 92b59a250817a1350d5948f241ca5e7c3ed9f9b70e427deb4c6d3cc88667ba9b`) — **nienaruszone i nieprzeliczane ponownie**.
>   - **Korzenie `1939..2047` (109 korzeni):** minimalna poprawka **F8a R2.1** (`certify_qh_slab_r2_1.cpp`), uruchamiana w **osobnym katalogu stanu** z **osobnym manifestem `run.json`**.
> - **Niezmienione artefakty:** zamrożony `F8a_R2/`, `F8a_R2_checkpoint/`, archiwum i checkpointy Sesji 1 (`F8a_R2_replay_AG_session01/` oraz lokalne `/home/krzys/f8a_r2_replay/run-01/state`) oraz manuskrypt `v0.15` pozostają całkowicie nienaruszone. Zakres nie obejmuje optymalizacji globalnej 3D.

---

## 1. Kontekst i diagnoza błędu Sesji 1

W Sesji 1 zamrożonego R2 (`F8a_R2_replay_AG_session01`) ukończono i kryptograficznie zweryfikowano **1939 / 2048** korzeni (`0..1938`, `173 771` liści: `63 025` Etap 1 + `110 746` Etap 2 + `0` Etap 3; `min_lb = 0.22508000365354119`, czyli zapas **`+3.65354116 × 10⁻⁹`** nad progiem maszynowym `0x1.ccf6be37de93bp-3 = 0.2250799999999999995159427613...` — z uwzględnieniem poprawki rachunkowej z `F8a_R2_replay_AG_session01_followup/ASSESSMENT_AND_NEXT_STEP.md`).

Przebieg zatrzymał się czysto (`EXIT_CODE = 2`) na komórce:
- `root = 1946` (`i = 30, j = 26`), `path = 112`, `depth = 6`,
- $p \in [\texttt{0x1.ecp-1},\; \texttt{0x1.edp-1}] = [0.9609375,\; 0.962890625]$ ($\Delta p = 1.953 \times 10^{-3}$),
- $\theta \in [\texttt{0x1.46b9c347764a5p+1},\; \texttt{0x1.49de02b1fedp+1}] \approx [2.552544,\; 2.577088]$ ($\Delta\theta = 2.454 \times 10^{-2}$).

W tej komórce `cph2 = 0.22705747` (`cph2 - target = 0.001977 < 0.002`), więc włączono Etap 3 (`certify_fock_order2`, $N = 352$). Podczas propagacji przedziałowych dżetów 2. rzędu (`run_j2`) efekt owijania (wrapping effect) na zbyt szerokim pudełku `depth=6` spowodował wzrost składników pochodnych 2. rzędu powyżej $\sqrt{\mathrm{DBL\_MAX}} \approx 1.34 \times 10^{154}$, co w `build_blk` przy kwadratowaniu `tot_r * tot_r` dało `+Inf` i wywołało wyjątek `NumericFailure("nonfinite intermediate")`.

W R2 zewnętrzny blok `catch (const NumericFailure&)` traktuje każdy `NumericFailure` jako błąd krytyczny (`unresolved`) bez podziału. Jest to słuszne zabezpieczenie przed nieoczekiwanymi błędami arytmetycznymi, ale w tym jednym miejscu zamieniło **niecertyfikowalnie dużą resztę Taylora** (normalny przypadek wymagający dalszego podziału komórki) w twarde zatrzymanie przebiegu.

---

## 2. Minimalna poprawka R2.1 i uzasadnienie matematyczne

Pełny diff źródła: [r2_1_vs_r2.diff](r2_1_vs_r2.diff) (`+45 / -17` linii względem `F8a_R2_checkpoint/certify_qh_slab_r2.cpp`, w tym 3 linie komentarza nagłówkowego).
Pełny diff kontrolera: [replay_r2_1_vs_r2.diff](replay_r2_1_vs_r2.diff) (wyłącznie zmiana domyślnej nazwy źródła i binarium na `certify_qh_slab_r2_1`).

### 2.1. Wprowadzone trzy chirurgiczne strażniki (wyłącznie wewnątrz `certify_fock_order2`)

**Nie wprowadzono żadnego ogólnego przechwytywania `NumericFailure`.** Wszystkie trzy zmiany wyłącznie powodują wcześniejszy, deterministyczny powrót `r3.ok = false` (wymuszający dalszy podział pudełka) w sytuacjach, w których komórka nie może zostać certyfikowana w Etapie 3:

1. **Strażnik skończonej skali przed przepełnieniem w `run_j2` (`JET2_ABORT_MAG = 1e60`):**
   - Po obliczeniu współczynników początkowych (`r_th`, `w_sq`, `c0`) oraz po każdym kroku rekurencji `rho[mm*N + n]` sprawdzany jest jawny skończony próg $\max |z_{\text{składowa}}| > 10^{60}$ (wszystkie 6/12 składowych `Jet2`/`CJet2`).
   - **Uzasadnienie bezpieczeństwa arytmetycznego:** ponieważ każdy krok rekurencji mnoży wartości pośrednie przez czynniki o rzędzie najwyżej $O(\sqrt{N}) \le 25$, przerwanie przy progu $10^{60}$ pozostawia ponad **240 rzędów wielkości** zapasu poniżej $\mathrm{DBL\_MAX} \approx 1.79 \times 10^{308}$ — przepełnienie do `Inf` w `run_j2` jest wykluczone, zanim jakakolwiek operacja przedziałowa mogłaby wygenerować `Inf`.
   - **Uzasadnienie poprawności dowodowej (soundness):** `run_j2` zwraca `false` → `certify_fock_order2` zwraca `fail` (`r3.ok = false`) → **liść nigdy nie jest akceptowany**, a komórka trafia wyłącznie do standardowego podziału adaptacyjnego. W najgorszym razie program wykona dodatkowy podział (zwiększając liczbę liści), nigdy nie osłabiając dolnego ograniczenia $P_H$.

2. **Strażnik skończonej skali przed kwadratowaniem w `build_blk` (`REM_ENTRY_ABORT = 1e6`):**
   - Bezpośrednio przed `r_sq = up(r_sq + up(up(tot_r * tot_r) + up(tot_i * tot_i)))` sprawdzany jest warunek `if (tot_r > REM_ENTRY_ABORT || tot_i > REM_ENTRY_ABORT) return false;`.
   - **Uzasadnienie matematyczne:** jeśli dla choć jednego elementu $(i,j)$ zachodzi `tot_r > 1e6` lub `tot_i > 1e6`, to z monotoniczności normy Frobeniusa i nierówności śladowej:
     $$\mathrm{rem\_frob\_ub} \ge 10^6 \implies \mathrm{rem\_tr\_ub} = \sqrt{m_{\mathrm{half}}}\,(\mathrm{rem}_e + \mathrm{rem}_o) > 10^6,$$
     a zatem:
     $$P_{H,\mathrm{lb}} = \frac{1}{2} - \frac{1}{4}\bigl(\mathrm{max\_corner\_tr} + \mathrm{rem\_tr\_ub}\bigr) - \mathrm{tail\_err} < \frac{1}{2} - 2.5 \times 10^5 \ll \mathrm{target}.$$
     Komórka **matematycznie nie może** zostać certyfikowana w Etapie 3.
   - **Uzasadnienie bezpieczeństwa arytmetycznego:** ograniczenie `tot_r, tot_i <= 1e6` gwarantuje dla $N \le 416$ ($m_{\mathrm{half}} \le 208$):
     $$r_{\mathrm{sq}} \le m_{\mathrm{half}}^2 \cdot 2 \cdot 10^{12} \le 43\,264 \cdot 2 \cdot 10^{12} \approx 8.65 \times 10^{16} \ll \mathrm{DBL\_MAX},$$
     co całkowicie eliminuje przepełnienie w `build_blk` dla wszystkich poprawnych skończonych wejść.

3. **Dokładne zwarcie `if (rem_tr_ub >= 2.0)` przed pętlą 4 diagonalizacji narożnikowych:**
   - Ponieważ `max_corner_tr >= 0` oraz `tail_err >= 0`, warunek `rem_tr_ub >= 2.0` matematycznie implikuje:
     $$P_{H,\mathrm{lb}} = \frac{1}{2} - \frac{1}{4}\bigl(\mathrm{max\_corner\_tr} + \mathrm{rem\_tr\_ub}\bigr) - \mathrm{tail\_err} \le \frac{1}{2} - \frac{2.0}{4} = 0 < \mathrm{target}.$$
   - Zwarcie zwraca `FockResult{false, 0.0, 0.0, pe_e + pe_o, te_e + te_o, 0.25 * rem_tr_ub, tail_err, N}`, zachowując informację kierunkową `(rem_p_contrib, rem_t_contrib)` dla podziału, pomijając 4 bezużyteczne diagonalizacje macierzy hermitowskich $176 \times 176$ i nigdy nie zmieniając wyniku dla żadnej komórki mogącej osiągnąć $P_{H,\mathrm{lb}} > 0$.

### 2.2. Czego R2.1 NIE zmienia (100% niezmienniczość względem zamrożonego R2)

- Dziedzina $Q_h$, dane wejściowe [qh_slab_inputs_r2.bits](qh_slab_inputs_r2.bits) (bajt-do-bajtu identyczne z R2, SHA-256 `3801a10e56cfb6269a10618ec1ead0b8ba6463c17a51ed909303bdd41de5e759`),
- próg akceptacji `0x1.ccf6be37de93bp-3`,
- wszystkie wzory Etapów 1, 2 i 3, arytmetyka przedziałowa z zaokrąglaniem na zewnątrz (`Iv`), ograniczenia BBP/FvdG, ogon Chernoffa, twierdzenie Weyla,
- wszystkie strażniki `NumericFailure`, `check_fp_environment()` / MXCSR oraz strażniki kompilacji (`-ffast-math`, `-ffinite-math-only`, `-DNDEBUG` → `#error`, `FMA_COUNT = 0`),
- siatka 2048 korzeni (`32 × 64`) oraz niezależny weryfikator topologii [verify_topology.py](verify_topology.py) (bajt-do-bajtu identyczny z R2).

---

## 3. Wyniki krótkich testów weryfikacyjnych R2.1

Wszystkie testy wykonano lokalnie na natywnym systemie plików Linux (`g++ 13.3.0`, `glibc 2.39`, `Python 3.12.3`, Intel Core Ultra 7 268V — 8 rdzeni fizycznych):

| Test | Log | Wynik | Kluczowe rezultaty |
| :--- | :--- | :---: | :--- |
| Kompilacja produkcyjna, `objdump`, strażniki ujemne, `--preflight` | [logs/build_and_preflight.log](logs/build_and_preflight.log) | **PASS** | `-O2 -std=c++17 -fopenmp -fno-fast-math -frounding-math -ffp-contract=off -Wall -Wextra`: `0` ostrzeżeń, **`FMA_COUNT=0`**, `3/3` ujemnych flag odrzucone przez `#error`, `--preflight` → `F8A_R2_WORKER_V1 2048 0x1.ccf6be37de93bp-3` |
| Wadliwa komórka `root=1946 path=112 depth=6` + 4 dzieci + pełne poddrzewo | [logs/test_r2_1_core.log](logs/test_r2_1_core.log) | **PASS** | `path=112` i wszystkie 4 dzieci: `ok=0` (bez `NumericFailure`). Pełne poddrzewo `path=112` certyfikowane: **`leaves=(0, 989, 129)`** (`1118` liści), **`unres=0`**, **`nf=0`**, **`min_lb=0.22508010583851176`**, `area_rel_err=0.000e+00`, `wall=85.19s` (8 wątków) |
| Zachowanie strażników `NumericFailure` i MXCSR | [logs/test_r2_1_core.log](logs/test_r2_1_core.log) | **PASS** | **`12/12` odrzuconych** (`NaN`, `Inf`, zła kolejność przedziału, dzielenie przez 0, ujemny `sqrt`, przepełnienie normy śladowej, macierz niehermitowska oraz 5 błędnych konfiguracji MXCSR) |
| Zgodność bajt-do-bajtu z R2 na `stress.tsv` (75 przypadków bliskich progowi) | [logs/test_r2_1_core.log](logs/test_r2_1_core.log) | **PASS** | **`75/75` zgodnych, `0` różnic** w `pass`, `N`, `lb`, `rem_total`, `tail_err`, aż do `min_\|margin\| = 1.475e-12` |
| Zgodność bajt-do-bajtu z R2 na `paths.tsv` (21 rzeczywistych liści S1/S2/S3) | [logs/test_r2_1_core.log](logs/test_r2_1_core.log) | **PASS** | **`21/21` zgodnych, `0` różnic** w `pass=1`, `N`, `lb` |
| Próba obsługi checkpointów R2.1 (`replay.py start/status/resume`) + test niekompletnego złożenia | [logs/test_r2_1_checkpoints.log](logs/test_r2_1_checkpoints.log) | **PASS** | `start --roots 1955,2047` → `EXIT=3` (`2/2048`), `status` → `EXIT=3`, `resume --roots 1955,2000,2047` → `EXIT=3` (`3/2048`, `6869` liści), `status` → `EXIT=3`; `verify_composite.py` na niekompletnym 3/109 R2.1 → poprawnie odrzucony (`EXIT=1`) |
| Weryfikator certyfikatu złożonego `verify_composite.py` (1939 R2 + 109 synt. R2.1 + 15 mutacji) | [logs/test_composite_verifier.log](logs/test_composite_verifier.log) | **PASS** | Rzeczywisty stan R2 (`1939` korzeni) + syntetyczny stan R2.1 (`109` korzeni): **`PASS`** (`173 880` liści, pełne pokrycie `2048/2048`); **`15/15` wrogich mutacji odrzuconych** |

---

## 4. Ocena empiryczna heurystyk podziału i bramki Etapu 3

Aby rzetelnie ocenić, czy zmiana heurystyki podziału lub bramki wejścia do Etapu 3 może przyspieszyć obliczenia bez osłabiania rygoru certyfikacji, przetestowano 4 warianty ze **100% identyczną matematyką, progami akceptacji i strażnikami R2.1** ([tests/bench_heuristics.cpp](tests/bench_heuristics.cpp), [logs/bench_heuristics.log](logs/bench_heuristics.log)) na trzech reprezentatywnych podobszarach:
- **DomA:** wadliwa komórka `root=1946, path=112, depth=6`,
- **DomB:** dyadyczny rdzeń `root=1942` obejmujący globalne minimum $(p^*, \theta^*)$ (100% liści Etapu 3),
- **DomC:** aktywna flanka Etapu 2 wewnątrz `root=1948` ($p \in [61/64, 62/64]$, dolna połowa $\theta$).

| Podobszar | Wariant | Parametry heurystyki | Wall (8T) | Suma CPU | Przysp. CPU | Liście `(S1,S2,S3)` | Wywołania `(S2,S3)` |
| :--- | :--- | :--- | ---: | ---: | ---: | :--- | :--- |
| **DomA** (`1946 p112`) | **H0 Minimal R2.1** | `m<0.002, wp<=4e-3, wt<=0.08, r2=15, r3=20` | **98.34 s** | **594.31 s** | **1.00×** | `(0, 989, 129)` | `(2235, 252)` |
| **DomA** (`1946 p112`) | H1 SplitRatio | `r2=25, r3=25` (reszta jak H0) | 110.82 s | 682.37 s | 0.87× | `(0, 989, 129)` | `(2235, 252)` |
| **DomA** (`1946 p112`) | H2 TightS3Gate | `wp<=5e-4, wt<=0.01` (reszta jak H0) | 105.46 s | 668.60 s | 0.89× | `(0, 989, 129)` | `(2235, 244)` |
| **DomA** (`1946 p112`) | H3 Combined | `m<0.006, wp<=5e-4, wt<=0.015, r2=25` | 134.62 s | 1031.36 s | 0.58× | `(0, 0, 256)` | `(511, 504)` |
| **DomB** (`1942 core`) | **H0 Minimal R2.1** | jak wyżej | 149.72 s | 1136.00 s | **1.00×** | `(0, 0, 256)` | `(511, 511)` |
| **DomB** (`1942 core`) | H1 SplitRatio | `r2=25, r3=25` | 147.20 s | 1110.56 s | 1.02× | `(0, 0, 256)` | `(511, 511)` |
| **DomB** (`1942 core`) | H2 TightS3Gate | `wp<=5e-4, wt<=0.01` | 137.92 s | 1048.53 s | 1.08× | `(0, 0, 256)` | `(511, 508)` |
| **DomB** (`1942 core`) | H3 Combined | `m<0.006, wp<=5e-4, wt<=0.015, r2=25` | 145.23 s | 1098.49 s | 1.03× | `(0, 0, 256)` | `(511, 510)` |
| **DomC** (`1948 flank`) | **H0 Minimal R2.1** | jak wyżej | 42.03 s | 304.32 s | **1.00×** | `(0, 1655, 0)` | `(3309, 0)` |
| **DomC** (`1948 flank`) | H1 SplitRatio | `r2=25, r3=25` | 42.10 s | 305.32 s | 1.00× | `(0, 1655, 0)` | `(3309, 0)` |
| **DomC** (`1948 flank`) | H2 TightS3Gate | `wp<=5e-4, wt<=0.01` | 40.28 s | 293.50 s | 1.04× | `(0, 1655, 0)` | `(3309, 0)` |
| **DomC** (`1948 flank`) | H3 Combined | `m<0.006, wp<=5e-4, wt<=0.015, r2=25` | **246.78 s** | **1325.87 s** | **0.23×** | `(0, 1655, 0)` | `(3309, 970)` |

### Wnioski z benchmarku i rekomendacja

1. **Brak uzasadnienia dla zmiany heurystyk podziału w R2.1 (`H0_Minimal_R2.1` pozostaje optymalny):**
   - W Etapie 3 (`DomB`) R2/R2.1 **już dzieli adaptacyjnie według rzeczywistej anizotropii reszty Taylora** (`rem_p_contrib >= rem_t_contrib`), dlatego zmiana stałego współczynnika `H1` daje identyczne drzewo podziałów.
   - Na szerokich pudełkach Etapu 3 (`DomA`) nasze strażniki pre-overflow (`JET2_ABORT_MAG`, `REM_ENTRY_ABORT`) i zwarcie `rem_tr_ub >= 2.0` **automatycznie przerywają bezużyteczne wywołania przed diagonalizacją w ułamku milisekundy**, więc zawężenie bramki `H2` oszczędza zaledwie 3–8 tanich wywołań (efekt w granicach szumu ~0–8%).
   - Wcześniejsze wejście do Etapu 3 (`H3`) jest **wyraźnie szkodliwe** (**4.3× wolniej** na flance `DomC`, **1.7× wolniej** na `DomA`), gdyż koszt 4 zespolonych diagonalizacji hermitowskich $176\times 176$ i propagacji `Jet2` przewyższa zysk ze zmniejszenia liczby podziałów tam, gdzie Etap 2 kończy szybko.
   - **Rekomendacja:** zachować **H0 (Minimal R2.1)** bez modyfikacji heurystyk — minimalizuje to powierzchnię audytu (`+45/-17` linii) i zachowuje pełną spójność drzewa z R2.
2. **Bezpieczne przyspieszenie operacyjne bez zmian w kodzie (szeregowanie `--roots`):**
   - Ponieważ `replay.py` zachowuje dokładnie kolejność podaną w `--roots` (`todo = [r for r in args.roots if r not in done]`), uruchomienie pozostałych 109 korzeni w kolejności **od najcięższych korzeni doliny**:
     `1942,1943,1941,1944,1940,1945,1939,1946,1947,1948,...,2047`
     od razu obsadza wszystkie 8 rdzeni 8 najcięższymi korzeniami (`1939..1946`), a po zakończeniu lżejszych z nich zwolnione rdzenie równolegle zamykają pozostałe 101 korzeni (`1947..2047`), eliminując bezczynność „ogona” (straggler tail) bez jakiejkolwiek ingerencji w certyfikator.

---

## 5. Niezależny weryfikator certyfikatu złożonego (`verify_composite.py`)

Skrypt [verify_composite.py](verify_composite.py) jest samodzielnym weryfikatorem typu *fail-closed* łączącym dwa osobne, niezmodyfikowane katalogi stanów:
- **stan R2** (`0..1938`, osobny `run.json`),
- **stan R2.1** (`1939..2047`, osobny `run.json`).

Weryfikator sprawdza bezwzględnie:
1. Osobne, kanoniczne manifesty `run.json` o **różnych `run_id`** i zgodnym wspólnym kontrakcie (`format`, `bits_sha256`, `threshold`, `threshold_hex`, `grid`, `system`, `machine`) oraz zgodność SHA-256 przekazanego pliku `qh_slab_inputs_r2.bits` (i opcjonalnie binariów/źródeł R2 oraz R2.1).
2. Czystość obu katalogów stanu (odrzuca dowiązania symboliczne, obce pliki, niekompletne pliki `.part-*` oraz uszkodzone pakiety).
3. Dokładną rozłączną sumę zbiorów korzeni:
   $$\mathrm{roots}(\mathrm{R2}) = \{0,\dots,1938\},\quad \mathrm{roots}(\mathrm{R2.1}) = \{1939,\dots,2047\},\quad \mathrm{roots}(\mathrm{R2}) \sqcup \mathrm{roots}(\mathrm{R2.1}) = \{0,\dots,2047\}.$$
4. Dla każdego z 2048 korzeni: kryptograficzną integralność pakietu (`run_id`, `root`, `bytes`, `sha256`), spójność nagłówków, dokładne arytmetycznie (`fractions.Fraction`) rozłączne pokrycie całego prostokąta korzenia liśćmi oraz $P_{H,\mathrm{lb}} > \texttt{0x1.ccf6be37de93bp-3}$ na każdym liściu.
5. Zapisuje pełny manifest pochodzenia JSON (`--out-json`, z mapowaniem każdego korzenia i obu manifestów `run.json`) oraz opcjonalny jawnie oznaczony ślad złożony `F8A_LEAVES_COMPOSITE_V1` (`--out-trace`).

Testy negatywne ([tests/test_composite_verifier.py](tests/test_composite_verifier.py)) potwierdziły odrzucenie **15/15** wrogich mutacji: identyczne `run_id`, niezgodne `bits_sha256`, niezgodny `threshold`, obcy plik, plik `.part-*`, nakładający się korzeń, brakujący korzeń, zły numer korzenia w R2/R2.1, podmieniony bajt w pakiecie, zły SHA-256 w kopercie, obcy `run_id` w pakiecie, liść poniżej progu, luka w pokryciu prostokąta oraz nieautoryzowane binarium.

---

## 6. Oszacowanie pozostałego czasu obliczeń (`1939..2047`)

Na podstawie rzeczywistych czasów Sesji 1 (`root 1938` = `46 778` liści, ~3 rdzenio-godziny) oraz zmierzonych czasów w `bench_heuristics` i próbie checkpointów (`DomB` 1/64 rdzenia `1942` = `1136 s` CPU; `DomA` 1/64 `1946` = `594 s` CPU; `DomC` 1/4 `1948` = `304 s` CPU; `root-1955` = `115` liści, ~1 s; `root-2047` = `2823` liści, ~30 s; `root-2000` = `3931` liści, ~2.5 min):

| Grupa korzeni | Liczba korzeni | Charakterystyka | Szacowana praca CPU |
| :--- | :---: | :--- | :---: |
| `1939..1946` (rdzeń doliny) | 8 | Najcięższe korzenie (`1941..1944` z Etapem 3, `1939, 1940, 1945, 1946` z gęstym S2+S3) | ~50–72 rdzenio-godzin |
| `1947..1954` (flanka wschodnia) | 8 | Szybki spadek gęstości podziałów (symetria względem `1934..1938`) | ~1.5–3 rdzenio-godziny |
| `1955..2047` (obszar zewnętrzny + $p \in [31/32,1]$) | 93 | Przewaga Etapu 1 i lekkiego Etapu 2 | ~1.5–3 rdzenio-godziny |
| **Razem (`1939..2047`)** | **109** | — | **~53–78 rdzenio-godzin** |

- **Szacowany czas zegarowy na 8 rdzeniach fizycznych (`--jobs 8`, kolejność `--roots` od najcięższych):** **ok. 8–12 godzin** (dominuje łączna praca 8 korzeni doliny + czas najwolniejszego pojedynczego korzenia `1942` lub `1943`, szacowany na ~8–12 h na 1 rdzeniu).
- Zalecany podział: **2–3 sesje po 4 godziny** z bezpiecznym zatrzymaniem `SIGTERM` i wznawianiem `replay.py resume` (checkpointy na natywnym ext4).

---

## 7. Instrukcja niezależnego audytu oraz dalszego replayu

### 7.1. Komendy dla niezależnego audytora (weryfikacja poprawki R2.1 przed replayem)

```bash
cd reviews/paper1/final_review_20261222/F8a_R2_1
sha256sum -c SHA256SUMS

# 1. Inspekcja minimalnego diffu względem zamrożonego R2
diff -u ../F8a_R2_checkpoint/certify_qh_slab_r2.cpp certify_qh_slab_r2_1.cpp
diff -u ../F8a_R2_checkpoint/replay.py replay.py
cmp -s ../F8a_R2_checkpoint/qh_slab_inputs_r2.bits qh_slab_inputs_r2.bits && echo "BITS IDENTICAL"
cmp -s ../F8a_R2_checkpoint/verify_topology.py verify_topology.py && echo "VERIFIER IDENTICAL"

# 2. Kompilacja + kontrola FMA=0 + preflight
g++ -O2 -std=c++17 -fopenmp -fno-fast-math -frounding-math -ffp-contract=off -Wall -Wextra \
  certify_qh_slab_r2_1.cpp -o /tmp/certify_qh_slab_r2_1
objdump -d /tmp/certify_qh_slab_r2_1 | grep -cE '\bv?f(n)?m(add|sub)' || true
/tmp/certify_qh_slab_r2_1 --preflight qh_slab_inputs_r2.bits 0x1.ccf6be37de93bp-3

# 3. Uruchomienie testów rdzeniowych (wadliwa komórka 1946/112, 12 strażników NF/MXCSR, 75 stress + 21 paths)
g++ -O2 -std=c++17 -fopenmp -fno-fast-math -frounding-math -ffp-contract=off -Wall -Wextra \
  tests/test_r2_1_core.cpp -o /tmp/test_r2_1_core
OMP_NUM_THREADS=8 /tmp/test_r2_1_core qh_slab_inputs_r2.bits ../F8a_R2_checkpoint/logs/stress.tsv ../F8a_R2_checkpoint/logs/paths.tsv

# 4. Test weryfikatora złożonego (wymaga rozpakowanego stanu R2 lub domyślnej ścieżki lokalnej)
python3 tests/test_composite_verifier.py
```

### 7.2. Komendy dalszego replayu R2.1 (DOPERO PO POZYTYWNYM AUDYCIE!)

> **UWAGA:** Stan zamrożonego R2 (`/home/krzys/f8a_r2_replay/run-01/state`) pozostaje **tylko do odczytu** i nigdy nie jest przekazywany do `replay.py` R2.1.

```bash
# Kompilacja produkcyjna na natywnym systemie plików Linux:
mkdir -p ~/f8a_r2_1_replay/bin
g++ -O2 -std=c++17 -fopenmp -fno-fast-math -frounding-math -ffp-contract=off -Wall -Wextra \
  certify_qh_slab_r2_1.cpp -o ~/f8a_r2_1_replay/bin/certify_qh_slab_r2_1

# Wygenerowanie listy 109 korzeni w kolejności od najcięższych (eliminacja ogona):
ROOTS_R21="1942,1943,1941,1944,1940,1945,1939,1946,$(seq -s, 1947 2047)"

# Sesja startowa R2.1 (NOWY katalog stanu ~/f8a_r2_1_replay/state!):
python3 replay.py start ~/f8a_r2_1_replay/state \
  --worker ~/f8a_r2_1_replay/bin/certify_qh_slab_r2_1 \
  --bits ./qh_slab_inputs_r2.bits \
  --jobs 8 --roots "$ROOTS_R21"

# Kolejne sesje (wznawianie po przerwaniu SIGTERM / budżecie czasowym):
python3 replay.py resume ~/f8a_r2_1_replay/state \
  --worker ~/f8a_r2_1_replay/bin/certify_qh_slab_r2_1 \
  --bits ./qh_slab_inputs_r2.bits \
  --jobs 8 --roots "$ROOTS_R21"

# Sprawdzenie statusu R2.1:
python3 replay.py status ~/f8a_r2_1_replay/state \
  --worker ~/f8a_r2_1_replay/bin/certify_qh_slab_r2_1 \
  --bits ./qh_slab_inputs_r2.bits
```

### 7.3. Końcowa weryfikacja certyfikatu złożonego (wszystkie 2048 korzeni)

Po ukończeniu wszystkich 109 korzeni `1939..2047` w `~/f8a_r2_1_replay/state`:

```bash
python3 verify_composite.py \
  /home/krzys/f8a_r2_replay/run-01/state \
  ~/f8a_r2_1_replay/state \
  --split 1939 \
  --bits ./qh_slab_inputs_r2.bits \
  --out-json ~/f8a_r2_1_replay/composite_provenance_2048.json \
  --out-trace ~/f8a_r2_1_replay/composite_leaves_2048.tsv
```

Po przejściu `verify_composite.py` (`EXIT=0`) końcowym etapem walidacji naukowej pozostaje niezależna weryfikacja najciaśniejszych liści w wysokiej precyzji (Arb / `python-flint`) na wyeksportowanym śladzie złożonym.
