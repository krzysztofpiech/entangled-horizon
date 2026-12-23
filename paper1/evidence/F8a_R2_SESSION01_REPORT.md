# F8a R2 — Raport z Sesji 1 docelowego replayu z checkpointami (AG/Neon)

- **Status przebiegu:** **PRZERWANY BŁĘDEM NUMERYCZNYM (`EXIT_CODE = 2`) — PRZEBIEG CZĘŚCIOWY (NIE JEST PEŁNYM CERTYFIKATEM)**
- **Źródło zamrożone:** commit `12c4e173e64b22c21a09c47a43d78880051498a8`, katalog `reviews/paper1/final_review_20261222/F8a_R2_checkpoint` (86/86 sum `SHA256SUMS` `OK`; nic nie zmodyfikowano).
- **Identyfikator przebiegu (`run_id`):** `92b59a250817a1350d5948f241ca5e7c3ed9f9b70e427deb4c6d3cc88667ba9b`
- **Natywny stan lokalny (zachowany nienaruszony na ext4):** `/home/krzys/f8a_r2_replay/run-01/state`
- **Środowisko sprzętowe i programowe:** Linux x86-64 (WSL2, kernel `6.18.58.1`), Intel Core Ultra 7 268V (**8 rdzeni fizycznych**, 1 wątek/rdzeń), 15 GiB RAM (13 GiB wolne), 929 GiB wolne na natywnym ext4 `/dev/sdf`, `g++ 13.3.0` (Ubuntu 24.04), `glibc 2.39`, `Python 3.12.3`.
- **Liczba procesów roboczych:** `--jobs 8` (`OMP_NUM_THREADS=1` na proces, łącznie ~150–250 MB RAM).

---

## 1. Wyniki testów wstępnych (preflight — wszystkie PASS)

Wszystkie wymagane testy przedprodukcyjne wykonano w czystych przestrzeniach roboczych przed uruchomieniem sesji 1 (logi w `logs/preflight/`):

| Test | Wynik | Kod wyjścia | Kluczowe potwierdzenie |
| :--- | :---: | :---: | :--- |
| `sha256sum -c SHA256SUMS` (`F8a_R2_checkpoint`) | **PASS** | `0` | **86/86 `OK`** |
| `run_short.sh` (venv: `flint 0.9.0`, `mpmath 1.3.0`, `numpy 2.5.5`, `scipy 1.18.1`) | **PASS** | `0` | 21/21 `paths.tsv`, 75/75 `stress.tsv`, 0 wyjątków BBP w R2, 7/7 błędnych konfiguracji FP odrzuconych, 12/12 Arb OK |
| `run_supplement.sh` | **PASS** | `0` | Fizyczność dokładna ułamkowo OK, 22/22 zaakceptowane (5 S1 + 5 S2 + 12 core S3) |
| `run_checkpoint_tests.sh` | **PASS** | `0` | **41/41** testów bezpieczeństwa, 1040 wierszy zgodnych bajt-do-bajtu (`sha256 3dc4fe9d...`) |
| Kompilacja produkcyjna + `objdump` + `--preflight` | **PASS** | `0` | `-O2 -std=c++17 -fopenmp -fno-fast-math -frounding-math -ffp-contract=off -Wall -Wextra`: 0 ostrzeżeń, **0 instrukcji FMA**, `F8A_R2_WORKER_V1 2048 0x1.ccf6be37de93bp-3`, SHA-256 binarium `a5dc0c86...` |
| Próba wznowienia (oddzielny katalog stanu, usunięty po teście) | **PASS** | `3/3/3/3` | `start --limit 4`, `status`, `resume --limit 2`, `status` → **6/2048** poprawnych korzeni |

---

## 2. Podsumowanie Sesji 1 (stan rzeczywisty — bez danych syntetycznych)

- **Start UTC:** `2026-12-23T02:01:51+00:00` | **Koniec UTC:** `2026-12-23T05:07:33+00:00`
- **Czas obliczeń:** **`11 142 s` (`3 h 05 min 42 s`)** (z budżetu 4 h — zatrzymano wcześniej z powodu wykrytego błędu `EXIT_CODE = 2` w korzeniu `1946`).
- **Ukończone i zweryfikowane korzenie:** **`1939 / 2048`** (ciągły zakres `0..1938`; brakujące 109 korzeni: `1939..2047`).
- **Zatwierdzone liście wg etapów (łącznie `173 771`):**
  - Etap 1 (BBP/FvdG + F7b): **`63 025`**
  - Etap 2 (Fock 0. rzędu + BBP): **`110 746`**
  - Etap 3 (Fock 2. rzędu, dżety 2D): **`0`**
- **Najmniejsza dotychczasowa dolna granica (wyłącznie z ukończonych korzeni `0..1938` — NIE utożsamiać z globalnym minimum!):**
  - `min_lb = 0.22508000365354119` (korzeń `1937`, 25 101 liści),
  - zapas nad dziesiętnym `0.22508`: **`+3.653541 × 10⁻⁹`**,
  - zapas nad progiem maszynowym `0x1.ccf6be37de93bp-3`: **`+3.623494 × 10⁻⁹`**.
- **Weryfikacja stanu po zatrzymaniu (`replay.py status`):** `CHECKED`, kod **`3`** (spójny stan częściowy, `0` plików `.part-*`, `0` obcych plików, `1940` plików w `state` = `run.json` + `1939` plików `root-*.ckpt`).
- **Weryfikacja kopii zapasowej (`state_backup_1939of2048.tar.xz`, 2.0 MB):** po rozpakowaniu do czystego katalogu `1940/1940` sum `SHA256` przeszło `OK`, a `replay.py status` na odtworzonym stanie zwrócił identyczne `CHECKED` i kod `3` (`logs/restore_verification.log`).

---

## 3. Diagnoza błędu zatrzymującego (`root=1946, path=112, depth=6`)

Log błędu (`logs/session01_replay.log`):
```text
SAVED root=1938 roots=1939/2048 leaves=46778 root_min=0.22508004842203067
WORK root=1946
First numeric failure root=1946 path=112 depth=6: nonfinite intermediate
Root 1946 failed, unresolved=1 fp=0 numeric=1
STOPPED: root 1946 failed with exit 1
```

Niezależna diagnoza na zamrożonym binarium i kodzie (`logs/diag_root1946.log`) ustaliła dokładną przyczynę:

1. **Dokładna komórka:** korzeń `1946` (`i = 30, j = 26`), ścieżka `path = 112` (`0b1110000`), głębokość `depth = 6`:
   - $p \in [0.9609375,\; 0.962890625]$ (`0x1.ecp-1`, `0x1.edp-1`, $\Delta p = 1.953 \times 10^{-3}$),
   - $\theta \in [2.5525440310417076,\; 2.5770877236478782]$ (`0x1.46b9c347764a5p+1`, `0x1.49de02b1fedp+1`, $\Delta\theta = 2.454 \times 10^{-2}$).
2. **Przebieg obliczeń na tej komórce:**
   - Etap 1 (`screen_fvdg`): `OK`, `lb1 = 0.091176`.
   - Etap 2 (`certify_fock_order0`): `OK`, `cph2 = 0.22705747231211185` ($N_2 = 320$, `lb2 = 0.148682`). Ponieważ `cph2 - target = 0.001977 < 0.002` oraz $\Delta p \le 0.004$ i $\Delta\theta \le 0.08$, włączono `try_ord2 = 1`.
   - Etap 3 (`certify_fock_order2`): **rzucił `NumericFailure("nonfinite intermediate")`**.
3. **Przyczyna pierwotna (przepełnienie owijania przedziałowego `Jet2` na zbyt szerokim pudełku `depth=6`):**
   - Na komórce o głębokości 6 rekurencja dżetów 2. rzędu (`run_j2`) w $N = 352$ krokach powoduje wykładniczy wzrost szerokości pochodnych 2. rzędu (`vpp`, `vpt`, `vtt`) powyżej $\sqrt{\mathrm{DBL\_MAX}} \approx 1.34 \times 10^{154}$, przez co kwadratowanie `tot_r * tot_r` w `build_blk` przepełnia się do `+Inf`, a strażnik `finite_value()` rzuca `NumericFailure`.
   - Bezpośredni test wszystkich 4 dzieci na `depth = 7` potwierdził to jednoznacznie: każde z 4 dzieci przeszło `certify_fock_order2` **bez wyjątku**, ze skończonymi resztami tuż poniżej progu $10^{154}$:
     - `split_p L`: `rem = 3.48e+126`, `split_p R`: `rem = 1.61e+127`,
     - `split_th L`: `rem = 1.79e+120`, `split_th R`: `rem = 3.47e+119`.
4. **Czego ten błąd NIE oznacza — i co realnie blokuje:**
   - **NIE jest** to kontrprzykład matematyczny przeciwko $P_H > 0.22508$: wartość w środku komórki to `cph2 = 0.227057`, czyli blisko $+2 \times 10^{-3}$ powyżej progu (`100×` powyżej minimalnego marginesu w dnie doliny).
   - **NIE jest** to błąd środowiska FP (`fp = 0`) ani kontrolera `replay.py` (kontroler zatrzymał się czysto z kodem `2` i zachował wszystkie `1939` zweryfikowanych checkpointów).
   - **JEST to natomiast realna blokada zamrożonego binarium R2:** w bazowym R0 przepełnienie dawało `r3.ph_lb = -Inf` i bezpieczny dalszy podział pudełka; w R1/R2 zewnętrzny blok `catch (const NumericFailure&)` przerywa komórkę jako `unresolved` bez podziału. W konsekwencji **niezmodyfikowane binarium R2 nie jest w stanie ukończyć korzenia `1946`** (wznowienie na tym samym binarium deterministycznie powtórzy ten sam wyjątek na `root=1946 path=112 depth=6`).

---

## 4. Szacowany czas pozostały do zakończenia i rekomendacja

- **Na niezmodyfikowanym binarium R2:** ukończenie `2048/2048` jest **zablokowane przez `root=1946`** (a potencjalnie także przez kolejne szerokie komórki `depth=6` w dnie doliny).
- **W przypadku decyzji autora o minimalnej poprawce (np. R2.1/R3):**
  - Złapanie `NumericFailure` (wyłącznie przepełnienia/niefinitywności w `certify_fock_order2`, z zachowaniem `check_fp_environment()` i bez akceptowania jakiegokolwiek liścia!) jako `r3.ok = false` → bezpieczny dalszy podział pudełka, i/lub zawężenie warunku wejścia `try_ord2` (np. `b.P.wid() <= 0.001 && b.Th.wid() <= 0.01`, co przy okazji eliminuje jałowe wywołania `run_j2` z `rem ~ 10^{120}`!).
  - Uwaga o kompatybilności checkpointów: `run.json` kryptograficznie wiąże `worker_sha256` i `source_sha256`, więc zmiana binarium wymaga nowego katalogu stanu (utrwalony obecny stan `1939/2048` pozostaje jednak pełnowartościowym dowodem cząstkowym zamrożonego R2 dla korzeni `0..1938`).
  - **Szacowany czas pozostałych korzeni (`1939..2047`) na 8 rdzeniach:** przy tempie z sesji 1 (`root 1938` = 46 778 liści, czas ok. 3 h na 1 rdzeniu; korzenie `1939..1945` pracowały równolegle po 1–3 h na pozostałych 7 rdzeniach przed zatrzymaniem), pełne przejście pozostałych 109 korzeni (`1939..1946` w dnie doliny + szybsze `1947..2047`) szacujemy na **ok. 7–9 godzin** czasu zegarowego na 8 rdzeniach (łącznie ~10–12 h dla całego 2048-korzeniowego replayu R2 na tym sprzęcie).

---

## 5. Instrukcja odtworzenia stanu (dla tej samej kompilacji R2)

```bash
# Odtworzenie zweryfikowanego stanu 1939/2048 na natywnym systemie plików Linux:
mkdir -p ~/r2_restored
tar -C ~/r2_restored -xJf state_backup_1939of2048.tar.xz
(cd ~/r2_restored/state && sha256sum -c /sciezka/do/state_files_SHA256SUMS)
python3 ../F8a_R2_checkpoint/replay.py status ~/r2_restored/state \
  --worker ./certify_qh_slab_r2 --bits ./qh_slab_inputs_r2.bits
# Oczekiwany kod wyjścia: 3 (CHECKED roots=1939/2048 leaves=173771 min_lb=0.22508000365354119)
```
