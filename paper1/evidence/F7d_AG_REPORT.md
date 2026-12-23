# Niezależny audyt certyfikatu matematyczno-numerycznego Horizon F7d (`F7d_AG`)

- **Data (UTC):** `2026-12-22T01:05:47Z` – `2026-12-22T01:51:02Z`
- **Środowisko:** Ubuntu 24.04.5 LTS (WSL2, `Linux 6.18.58.1-microsoft-standard-WSL2 x86_64`, 8 rdzeni CPU), Python `3.12.3` (`numpy 2.5.5`, `scipy 1.18.1`, `mpmath 1.3.0`, `sympy 1.14.0`; do reprodukcji F7d izolowane tymczasowe venv z `python-flint==0.9.0`), `g++ 13.3.0` (C++20, bez `-ffast-math`/`-DNDEBUG`), Lean 4 (`lake env lean`).
- **Źródła (wyłącznie do odczytu, bez modyfikacji):** `/home/krzys/research/HorizonLean/F7_audit/Horizon_F7d/` (`sha256sum -c SHA256SUMS` — **27/27 `OK`** przed i po audycie; zgodne z `/mnt/c/Users/krzys/Downloads/Horizon_F7d.zip`, SHA-256 `c530bfca810b9b3e1f9fb6804e8e338c319e44ebd2b778c6178677d345b0b53e`).
- **Katalog artefaktów audytu:** `reviews/ai/F7d_AG/20261222_010547Z/`

---

## 1. Werdykt końcowy

> **POTWIERDZONE JAKO DOWÓD WSPOMAGANY KOMPUTEROWO (CAP) Z ZASTRZEŻENIAMI ARCHITEKTONICZNYMI I FORMALIZACYJNYMI — NIE STANOWI PEŁNEJ FORMALIZACJI W LEAN 4.**

1. **Status twierdzenia F7d jako CAP:** Łączne wyniki trzech niezależnych audytorów (`@analytic`, `@numeric`, `@verifier`) **wystarczają do potwierdzenia twierdzenia F7d** jako matematycznego dowodu wspomaganego komputerowo: dla wszystkich $a = a_p L \ge 1$ wraz z granicą $a_p L \to \infty$ (tj. $u = 1/a \in [0, 1]$), przy $N=6, s=3, \Lambda_M L = 0.5$ i ostrych krawędziach, dla wszystkich $q > 0$ istnieje dokładnie jeden optymalny próg homodynowy $q_*(a) \in (\frac{11}{128}, \frac{37}{256})$ w rodzinie F7b, z prostą największą wartością osobliwą ($\mu > \nu$, $D > 0$) i ścisłą wklęsłością ($\partial_q^2 \mu < 0$) w optimum. **Nie wykryto żadnej luki krytycznej (0 luk blokujących).**
2. **Status formalizacji w Lean 4:** `ThresholdUnique.lean` kompiluje się czysto (`exit_code = 0`, brak `sorryAx`, aksjomaty wyłącznie `[propext, Classical.choice, Quot.sound]`), jednak formalizuje tylko końcowy jednowymiarowy krok topologiczny na domkniętym `[L, R]`. Most $C^2 \land (\mu' \ne 0 \lor \mu'' < 0) \Rightarrow \mathrm{NoValley}$, ścisła otwartość $(\frac{11}{128}, \frac{37}{256})$, wyprowadzenia analityczne, budżety błędów i certyfikat przedziałowy pozostają na poziomie CAP (co `PROOF.md` §6 i `README.md` jawnie odnotowują).

---

## 2. Podsumowanie prac trzech niezależnych wykonawców

### 2.1. `@analytic` — wyprowadzenia analityczne, ogony, kwadratura, interpolacja i Lean
Pełny raport: `analytic/analytic_audit.md`, kod: `analytic/verify_bounds.py`, log: `analytic/analytic_run.log`.
- **Algebra modelu (SymPy 1.14.0):** Potwierdzono przejście z `Horizon-Paper1-v09.tex` przez F7b/F7c do F7d (`T_j, S_j, P_j, m_0, D`), nierówność Cauchy'ego–Schwarza $t_j \le 1$ oraz $\mu \le \tanh 6 < 1$ (implikującą $E \succ 0$), monotoniczność $dP_{\mathrm{hom}}/dR < 0$, arytmetykę dżetów i schemat Hornera.
- **Stałe i budżety błędów (`mpmath` 80 dps, bez FLINT):**
  - Stała normalizacyjna $K_H = 0.05124010546\dots$ (różnica vs `global.log`: `3.36e-52`).
  - Jednostajny ogon IR na $q \in (0, 2^{-34}]$: $\le 0.045619 < 0.046 < 0.1$.
  - Elipsa Bernsteina $\mathcal{E}_{1.2}$ dla kwadratury GL w $v$: błąd 2D $\le 8.04 \times 10^{-53}$, 1D $\le 9.67 \times 10^{-49}$; elipsa $\mathcal{E}_4$ w $u$: $B_0 = 5.62 \times 10^5 < 10^6$, błąd interpolacji Czebyszewa ($N=64$) $\le 1.57 \times 10^{-22} < 10^{-20}$.
  - Ogony Taylora w $z$ ($n \ge 33$): $6.73 \times 10^{-20} < 10^{-17}$, $2.24 \times 10^{-18} < 10^{-16}$, $3.62 \times 10^{-17} < 10^{-14}$; wszystkie dyski Cauchy'ego ściśle oddzielone od biegunów $q \in i\mathbb{Z}$ ($\Re q \ge B/4 > 0$).
- **Lean 4 (read-only):** `lake env lean` zakończony kodem `0`, brak `sorryAx`.

### 2.2. `@numeric` — 8-rdzeniowa reprodukcja przedziałowa, pokrycie i spot-checki
Pełny raport: `numeric/numeric_audit.md`, kody: `numeric/audit_coverage.py`, `numeric/independent_spotcheck.py`, logi: `numeric/repro_run.log`, `numeric/coverage_audit.log`, `numeric/spotcheck_run.log`, wyniki: `numeric/spotcheck_results.csv`, `numeric/repro_*`.
- **Reprodukcja 8-rdzeniowa (`bash replay.sh 8`, bez `-O`, `-ffast-math`, `NDEBUG`):**
  - Czas wykonania: `7m 34.99s` (User `1739.33s`, średnio `385%` CPU — ograniczone jednowątkowym ogonem bloku `part=15` w `arb_cover.py`).
  - `grid.bin` (`55 148 544` B): **bitowo identyczny SHA-256** z `GRID.sha256` (`f030b2ac258629bd4251e24f53245c8b0e10e5607df802112317729cc30d6667`).
  - `global.log`, `transform.log` (16 bloków), `fast.csv`/`fast.log` (**2 139 904** liści C++, 256 slabów, `max_dep=14`) oraz `arb_result.json`/`arb.log` (**2 156 063** liści Arb, 256 slabów): **100% zgodności z dostarczonymi plikami referencyjnymi**.
- **Kompletność pokrycia i bezpieczeństwo IEEE-754:**
  - 16 stycznych bloków diadycznych w $u \in [0, 1]$ (włącznie z $u = 0$ na lewym brzegu `l=0, t=-1`), 68 stycznych paneli w $q \in [2^{-34}, 1]$, ogon IR $(0, 2^{-34}]$ i ogon UV $[1, \infty)$ (zapas kotwicy $\mu_{\mathrm{anc}} - \mathrm{UV} \ge 1.880 \times 10^{-3}$ na wszystkich 256 slabach).
  - Dwustronna certyfikacja końców pasma $\frac{11}{128}$ i $\frac{37}{256}$ (zarówno `band=False`, jak i `band=True`).
  - Wszystkie 900 styków bloków w $u$ i 6 432 styki paneli w $q$ w `grid.bin` mają niepuste przecięcie.
  - Dezasemblacja `./cover`: `0` instrukcji FMA, `0` x87, `4` SSE2 `sqrtsd`, `46` wywołań `__assert_fail`; zgodność `up()`/`dn()` z `nextafter` na 24 przypadkach brzegowych.
- **Niezależne spot-checki (36 dps `mpmath`, bez `grid.bin`/`certify.py`):**
  - 24 nowe punkty $a \in [1.02, 10^6]$ oraz $a = \infty$: **24/24** $q_*(a) \in (\frac{11}{128}, \frac{37}{256})$ i **24/24** ścisłe zawieranie wszystkich 6 całek oraz $(\mu, \mu', \mu'')$ wewnątrz przedziałów `grid.bin`.

### 2.3. `@verifier` — weryfikacja sceptyczna: punkty między dawnymi 15 punktami i granica $a_p L \to \infty$
Pełny raport: `verifier/f7d_verdict.md`, kod: `verifier/verify_f7d_verdict.py`, log: `verifier/verifier_run.log`.
- **Pomiędzy dawnymi 15 punktami `F7c_summary.csv`:**
  - Precyzyjne maksimum krzywej $q_*(a)$ wypada w **$a_{\mathrm{peak}} = 7.9267$** ($u = 0.12616$, dokładnie między dawnymi punktami F7c $a = 6.813$ i $10.0$): $q_*(a_{\mathrm{peak}}) = 0.14230747$, margines do górnego brzegu $\frac{37}{256} = 0.14453125$ wynosi **`2.2238e-3 > 0`** ($\mu'' = -0.06659 < 0$).
  - Najbliższe zbliżenie do dolnego brzegu $\frac{11}{128} = 0.0859375$ występuje w **$a = 1.0$**: $q_*(1) = 0.08622642$, margines **`2.8892e-4 > 0`**, $\mu'(\frac{11}{128}) = +8.027 \times 10^{-4} > 0$, $\mu''(q_*) = -2.7644 < 0$.
  - **Weryfikacja wyróżnika $D(u, q)$:** rząd $D \sim 10^{-15}$ w okolicy $a \approx 8$ wynika ze skalowania $D \sim g^{-6}|C|^2$ ($g = \cosh 6 - 1 \approx 200.72$), a nie z degeneracji. Skan 2D (234 punkty) wykazał 4 linie $\Re C = 0$ (m.in. $a = 7.3963$), lecz wszędzie $\Im C \ne 0$ i $\beta_A\alpha_B - \alpha_A\beta_B \ne 0$, dając globalne minimum skanu $D_{\min} = 1.030 \times 10^{-15}$ przy bezwymiarowej przerwie spektralnej $\sqrt{D}/m_0 = 1.322 \times 10^{-3}$ ($\mu - \nu = 1.314 \times 10^{-3}$). Ponadto akceptacja każdego liścia w paśmie `E` wymaga `rad.v.l > 0`, co rygorystycznie certyfikuje $D > 0$ i regularność $C^\omega$ na całym $[0, 1] \times [\frac{11}{128}, \frac{37}{256}]$.
- **Granica $a_p L \to \infty$ ($u \to 0^+$):**
  - Podwójne rygorystyczne uzasadnienie zamiany granicy i całkowania: jednostajna majoranta z jednokrotnego IBP $|F_u(t)| \le M_1 / |t|$ ($M_1 = 3.4179$ dla wszystkich $u \in [0, 1]$) oraz zbieżność Plancherela $\|F_u - F_0\|_{L^2} \le 6.0801\,|u|$.
  - Dokładna parzystość $|\mu(+0.2, 0.11) - \mu(-0.2, 0.11)| = 0.0$ (34 dps) oraz kwadratowe skalowanie $q_*(u) = q_*(0) + 4.8612051\,u^2 + O(u^4)$ ($q_*'(0) = 0$), gdzie $q_*(\infty) = 0.090832438490749111747$, $\mu_*(\infty) = 0.9956877260835993$, $\mu'' = -0.1533165 < 0$.
  - Pozorna różnica `+6.23e-14` w $q_*(\infty)$ między `@analytic` a `@numeric` została w 100% wyjaśniona błędem obcięcia centralnej różnicy skończonej (`h_fd = 1e-7`) w `verify_bounds.py` (`-(h^2/6)*(mu'''/mu'') = +6.2260e-14`, zgodność z błędem względnym `2.96e-5`); `@verifier` i `@numeric` zgadzają się do `2.27e-22`.

---

## 3. Skonsolidowany rejestr luk, ryzyk i uwag

| Waga | ID | Opis | Wpływ na F7d |
| :--- | :--- | :--- | :--- |
| **KRYTYCZNE** | — | **Brak (0 luk krytycznych).** | Brak luki unieważniającej CAP. |
| **ŚREDNIE** | **M1** | **Wspólny `grid.bin` (`certify.py → nodes.py → transform.py`)** dla obu pokryć (`cover.cpp` i `arb_cover.py`) — pojedynczy punkt awarii wspólny obu certyfikatorom. Zmitigowane wybiórczym audytem kodu i 24+234 niezależnymi obliczeniami w `mpmath`, ale pełna niezależność wymagałaby drugiego, niezależnego generatora `grid.bin`. | Ograniczenie niezależności łańcucha CAP (nie wykazano błędu). |
| **ŚREDNIE** | **M2** | **Ograniczony zakres `ThresholdUnique.lean`:** formalizuje wyłącznie 1D krok topologiczny na domkniętym `[L, R]` (bez otwartości `(11/128, 37/256)` w konkluzji, mostu $C^2 \Rightarrow \mathrm{NoValley}$, parametru $u$, ogonów IR/UV i certyfikatu numerycznego). | Wyklucza nazywanie F7d w pełni sformalizowanym w Lean 4 (zgodnie z `PROOF.md` §6). |
| **NISKIE** | **L1–L4** | Drobne uwagi redakcyjno-higieniczne: brak 1-zdaniowego uzasadnienia IBP/Plancherela dla $\lim_{u\to 0^+}$ w `PROOF.md`; import archiwalnego `prep.csv` w `certify.py`; `sq()` underflow (fail-closed) i brak jawnego testu MXCSR FTZ/DAZ w `cover.cpp`; drobne rozbieżności opis/kod (*„geometric mean”* w `PROOF.md` §4.3, `1/u` w `nodes.py`, asercja `abs(F0)>0.12` w `certify.py`, brak licznika `joint` w `arb_cover.py`). | Bez wpływu na poprawność matematyczną. |

---

## 4. Komendy odtworzenia (Ubuntu WSL2)

```bash
# 1. Kontrola nienaruszalności źródeł F7d
(cd /home/krzys/research/HorizonLean/F7_audit/Horizon_F7d && sha256sum -c SHA256SUMS)

# 2. Audyt analityczny + kompilacja ThresholdUnique.lean (read-only)
/home/krzys/envs/research/.venv/bin/python \
  /mnt/c/Users/krzys/Documents/horizon-information/reviews/ai/F7d_AG/20261222_010547Z/analytic/verify_bounds.py
(cd /home/krzys/research/HorizonLean && \
  /home/krzys/.elan/bin/lake env lean /home/krzys/research/HorizonLean/F7_audit/Horizon_F7d/ThresholdUnique.lean)

# 3. Niezależna weryfikacja sceptyczna (@verifier)
/home/krzys/envs/research/.venv/bin/python \
  /mnt/c/Users/krzys/Documents/horizon-information/reviews/ai/F7d_AG/20261222_010547Z/verifier/verify_f7d_verdict.py

# 4. Pełna 8-rdzeniowa reprodukcja certyfikatu F7d (w izolowanej kopii roboczej)
#    (wymaga tymczasowego venv z python-flint==0.9.0; szczegóły w numeric/repro_run.log)
# cp -a /home/krzys/research/HorizonLean/F7_audit/Horizon_F7d /tmp/f7d_repro
# uv venv /tmp/f7d_venv && uv pip install --python /tmp/f7d_venv/bin/python python-flint==0.9.0
# (cd /tmp/f7d_repro && PATH="/tmp/f7d_venv/bin:$PATH" bash replay.sh 8)

# 5. Kontrola sum SHA-256 artefaktów audytu F7d_AG
(cd /mnt/c/Users/krzys/Documents/horizon-information/reviews/ai/F7d_AG/20261222_010547Z && sha256sum -c SHA256SUMS)
```
