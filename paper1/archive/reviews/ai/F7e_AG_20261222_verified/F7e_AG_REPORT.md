# Niezależny audyt poprawionego twierdzenia Horizon F7e (`F7e_AG`)

- **Data (UTC):** `2026-12-22T02:15:11Z` – `2026-12-22T02:35:00Z`
- **Audytowane materiały (GitHub checkpoint):** `https://github.com/krzysztofpiech/horizon-information/tree/main/reviews/ai/F7_checkpoint_20261222_Lean_stage4` (`F7e_uniform_crossover.md`, `Meta_F7e_third_review.md`, `README.md`, `SHA256SUMS` — 4/4 `OK`), wraz z dokumentami kontekstowymi z poprzednich checkpointów (`F7e_phase_correction.md`, `check_ir_phase.py`, `check_ir_phase.log`, `certify_phase_zeros.py`, `certify_phase_zeros.log` oraz bazowym `Horizon_F7e/PROOF.md`).
- **Środowisko niezależnej weryfikacji:** Ubuntu 24.04.5 LTS (WSL2, `Linux 6.18.58.1-microsoft-standard-WSL2 x86_64`), `/home/krzys/envs/research/.venv/bin/python` — Python `3.12.3`, `mpmath 1.3.0`, `sympy 1.14.0` (**bez `grid.bin`, bez `certify.py`, bez `python-flint`**).
- **Katalog artefaktów audytu:** `reviews/ai/F7e_AG/20261222_021511Z/`
- **Nienaruszalność źródeł:** Manuskrypt `Horizon-Paper1-v09.tex` i wszystkie pliki projektu pozostają bez zmian. Zgodnie z poleceniem nie powtarzano pełnego audytu F7d (plik `F7dStage4.lean` z checkpointu dotyczy etapu 4 formalizacji Lean dla F7d, a nie F7e).

---

## 1. Werdykt końcowy

> **WERDYKT: POTWIERDZONE ANALITYCZNIE I ZWERYFIKOWANE NIEZALEŻNIE NUMERYCZNIE BEZ `grid.bin` — 0 LUK KRYTYCZNYCH (z 5 uwagami uściślającymi E1–E5).**

Poprawione twierdzenie F7e w `F7e_uniform_crossover.md` (wraz z korektą fazową `F7e_phase_correction.md` i certyfikatem 4 prostych zer `certify_phase_zeros.py`) jest **matematycznie poprawne**:
1. **Jednostajne rozwinięcie drugiego rzędu (1)** zachodzi z jednostajną resztą $O(1/\ell) + O(q\ell^3) = o(1)$ na całym przedziale $u = 1/(a_p L) \in [0, 1]$.
2. **Twierdzenie o przejściu (crossover) (2)** poprawnie łączy reżim $q \log^2(1/q)$ poza zerami z reżimem $q \log(1/q)$ w warstwie brzegowej szerokości $O(1/\ell)$ wokół każdego z czterech prostych zer fazowych $u_i \in (0, 1)$, ze ściśle dodatnim profilem granicznym dla każdego $\xi \in \mathbb{R}$.
3. **Jednostajne dwustronne oszacowanie (3)** $K_- q \ell (1 + \ell |G(u)|) \le \mu(q, u) \le K_+ q \ell (1 + \ell |G(u)|)$ (oraz odpowiadające oszacowanie luki homodynowej $\frac{1}{2} - P_{\mathrm{hom}}^{\mathrm{opt}}$ z czynnikiem $\frac{\varphi(1)}{2}$) jest matematycznie domknięte i ma ściśle dodatni współczynnik dolny $K_- > 0$ na całym $[0, 1]$. Co więcej, jego dowód **nie wymaga** nawet certyfikatu liczby zer (Uwaga **E1**).
4. **Korekta do recenzji Meta AI** (brakujący wyraz krzyżowy w nierówności Cauchy'ego–Schwarza) jest w pełni trafna i została potwierdzona jawnym kontrprzykładem numerycznym.
5. **Niezależna weryfikacja bez `grid.bin` i bez FLINT (`audit_f7e.py`):** W `mpmath.iv` certyfikowano **dokładnie 4 proste zera fazowe** na $[0, 1]$, a metodą Parsevala + transformaty Hilberta w przestrzeni $v$ (bez błędu ogona $t^{-2}$) wyznaczono wszystkie 4 współczynniki asymptotyczne $2\pi \|N(u_i)\|_2$ z pełną zgodnością wewnątrz przedziałów z `certify_phase_zeros.log`, a także potwierdzono bezpośrednio profil przejścia (2), 9 wartości `check_ir_phase.log` oraz stałe dwustronne (3) na 61-punktowym skanie $[0, 1]$.

---

## 2. Szczegółowy audyt analityczny założeń i dowodu

### 2.1. Korekta do recenzji Meta AI (nierówność Cauchy'ego–Schwarza)
Potwierdzono dokładnie tożsamość $e^{-\pi t}(1+b) = \sqrt{b(1+b)}$ oraz ciąg nierówności (wiersze 16–19 `F7e_uniform_crossover.md`):
$$(I_A + |C|)^2 \le w_A \int_q^\infty \frac{(\sqrt{(1+b)p} + \sqrt{br})^2}{1+2b}\,\mathrm{d}t \le w_A \int_q^\infty (p+r)\,\mathrm{d}t \le w_A.$$
Propozycja Meta AI $w_A(P_A + P_B/2)$ pomija dodatni wyraz krzyżowy $2\sqrt{b(1+b)pr}$ w liczniku. W `audit_f7e.py` (Part 1) sprawdzono jawny kontrprzykład dla równych wąskich paczek o $P_A = P_B = 1/2$ skupionych w $t_0 = 10^{-6}$:
$$\frac{(I_A + |C|)^2}{w_A} = 0.999999999998 > \frac{3}{4} = P_A + \frac{P_B}{2}, \qquad \frac{(I_A + |C|)^2}{w_A} < 1 = P_A + P_B.$$
Poprawna granica F7d/F7e $\mu \le \tanh(2|s|) < 1$ pozostaje w pełni ważna (także w przypadku $F(0) = 0$).

### 2.2. Jednostajność reszt i poprawność równania (1)
Dla ustalonego $s \ne 0$ i unormowanej ostrej rodziny Gaussa ($N=6$, $\Lambda_M L = 1/2$, $u \in [0, 1]$) sprawdzono w 60-cyfrowym `mpmath` (`audit_f7e.py`, Part 2) wszystkie jednostajne stałe modelu:
- $K_H = 0.051240105464897399285039345867879459$ (zbieżność $n_v=320, k_{\max}=36$ vs $480, 40$: $5.27 \times 10^{-76}$),
- $\sup_{u,t} |F_u(t)| \le \int H(v)\,\mathrm{d}v = 0.375798 < 1$,
- $\sup_{u,t} |\partial_t F_u(t)| \le \int |v| H(v)\,\mathrm{d}v = 0.647201 < 4$,
- jednostajna stała Lipschitza produktów $|F(\pm t)|^2$ i $\overline{F(-t)F(t)}$: $2\|H\|_{L^1}\||v|H\|_{L^1} = 0.486433 < 8$,
- jednostajna granica odjętej funkcji podcałkowej IR na $(0, q_m]$: $0.149443 < 3.0$ (w pełni uzasadnia promienie $3q_m$ i $6q_m$),
- jednostajna majoranta IBP: $|F_u(t)| \le M_1 / |t|$ z $M_1 = H(-\ln 2) + \int |H'| + \int e^v H = 3.418246$ dla wszystkich $u \in [0, 1]$ oraz ciągłość Plancherela $\|F_u - F_{u_0}\|_{L^2} \le 6.080141 |u - u_0|$,
- jednostajna dodatniość $c(u) = |F_u(0)|^2$: na skanie 1001 punktów $\min_{u\in[0,1]} c(u) = 0.0170442490203$ (w $u = 1$; analitycznie $> 0$ z F7c §3).

Z tych oszacowań wynika jednostajna zbieżność na $u \in [0, 1]$:
- $I_j(q, u) = \frac{c(u)}{2\pi}\ell + a_j(u) + O(q)$ oraz $C(q, u) = \frac{d(u)}{2\pi}\ell + c_1(u) + O(q)$, gdzie $a_j, c_1, M_{j0}, N, P$ są ciągłe (w istocie gładkie) na $[0, 1]$ (tw. Lebesgue'a na $[0, 1]$ przez stałą Lipschitza oraz na $[1, \infty)$ przez $M_1/|t|$ i Plancherela),
- $U_j(q, u) = \frac{c(u)}{4\pi^2 q} + O(\ell)$, skąd $w_j = \frac{c(u)}{2\pi^2 q}[1 + O(q\ell)]$ jednostajnie (ponieważ $c(u) \ge c_{\min} > 0$),
- symetryczność $A_j = S_j^{-1/2} T_j = (\mathbf{1} + g M_j^2/w_j)^{-1/2} M_j/\sqrt{w_j}$ (bo $S_j$ jest wielomianem od symetrycznego $T_j$) daje $A_B^\top = A_B$,
- czynnik $(\mathbf{1} + g M_j^2/w_j)^{-1/2} = \mathbf{1} + O(q\ell^2)$ wnosi do nawiasu w (1) poprawkę $O(q\ell^3)$, poprawka z mianownika $w_j^{-1/2}$ wnosi $O(q\ell^2)$, a iloczyn wyrazów stałych $\frac{\pi^2}{c(u)\ell} M_{A0}(u) Z M_{B0}(u)$ wnosi dokładnie $O(1/\ell)$.

Symbolicznie w `SymPy` (`audit_f7e.py`, Part 1) zweryfikowano $P^2 = P$, $P Z P = \frac{G}{c} P$ oraz że w bazie ortonormalnej $\{e, k\}$ w zerze fazowym ($\Re d = 0, \Im d = \varepsilon c$) zachodzi dokładnie:
$$N(u_i) = P Z M_{B0} + M_{A0} Z P = \begin{pmatrix} 2 X_i & B_{B,i} \\ B_{A,i} & 0 \end{pmatrix}, \qquad B(u_i) = \max(\|P N (\mathbf{1}-P)\|_2, \|(\mathbf{1}-P) N P\|_2) = \max(|B_{A,i}|, |B_{B,i}|).$$
Zatem (1) zachodzi nie tylko z jednostajnym $o(1)$, lecz z wyraźną jednostajną resztą $O(1/\ell)$.

### 2.3. Przejście między reżimami $q \log^2(1/q)$ i $q \log(1/q)$ — równanie (2)
Dla $u(q) = u_i + \xi/\ell$ ($\xi \in K \subset \mathbb{R}$ zwarty):
- Ponieważ wszystkie 4 zera $u_i$ leżą ściśle wewnątrz $(0, 1)$, dla małych $q$ zachodzi $u(q) \in (0, 1)$.
- Z gładkości $G \in C^\infty$ i $G(u_i) = 0$ mamy $\ell G(u_i + \xi/\ell) = G'(u_i)\xi + O(1/\ell)$ jednostajnie na $K$; z ciągłości $P, N$ (w istocie gładkości) mamy $P(u(q)) \to P(u_i)$ i $N(u(q)) \to N(u_i)$ jednostajnie na $K$.
- W bazie $\{e(u_i), k(u_i)\}$ macierz graniczna w (2) ma postać jawną (zweryfikowaną w `SymPy`):
  $$T_i(\xi) = G'(u_i)\xi P(u_i) + \pi N(u_i) = \begin{pmatrix} \alpha_i(\xi) & \pi B_{B,i} \\ \pi B_{A,i} & 0 \end{pmatrix}, \qquad \alpha_i(\xi) := G'(u_i)\xi + 2\pi X_i.$$
- Jej norma spektralna wynosi dokładnie:
  $$\|T_i(\xi)\|_2 = \sqrt{\frac{\tau_i(\xi) + \sqrt{\tau_i(\xi)^2 - 4\pi^4 B_{A,i}^2 B_{B,i}^2}}{2}}, \qquad \tau_i(\xi) = \alpha_i(\xi)^2 + \pi^2(B_{A,i}^2 + B_{B,i}^2).$$
- **Własności graniczne i ścisła dodatniość:**
  - Dla $|\xi| \to \infty$: $\|T_i(\xi)\|_2 = |G'(u_i)|\,|\xi| + O(|\xi|^{-1})$, co gładko skleja się z reżimem zewnętrznym $2 h |G(u)| q \ell^2 \approx 2 h |G'(u_i)|\,|u - u_i| q \ell^2$.
  - Dokładne minimum po $\xi \in \mathbb{R}$ wypada nie w $\xi = 0$, lecz w lekko przesuniętym punkcie $\xi_{*,i} = -\frac{2\pi X_i}{G'(u_i)}$ (gdzie $\alpha_i(\xi_{*,i}) = 0$) i wynosi:
    $$\min_{\xi \in \mathbb{R}} \|T_i(\xi)\|_2 = \pi \max(|B_{A,i}|, |B_{B,i}|) = \pi B(u_i) \ge \frac{\pi}{2}(B_{A,i} + B_{B,i}) > 0.$$
  - Ścisła dodatniość $B_{A,i} + B_{B,i} > 0$ wynika z oszacowania podcałkowego:
    $$B_{A,i} + B_{B,i} = \int_0^\infty (1+b)\Big(|m|^2 + |f|^2 - 2\varepsilon e^{-\pi t}\Im(\overline{mf})\Big)\,\mathrm{d}t \ge \int_0^\infty (1+b)(1 - e^{-\pi t})(|m|^2 + |f|^2)\,\mathrm{d}t > 0,$$
    gdyż $2|\Im(\overline{mf})| \le 2|m||f| \le |m|^2 + |f|^2$, $1 - e^{-\pi t} > 0$ dla $t > 0$, a $\int_0^\infty (|m|^2 + |f|^2)\,\mathrm{d}t = 1$.
- **Przeniesienie na lukę homodynową:** W `SymPy` potwierdzono $\frac{1}{2} - P_{\mathrm{hom}}(\mu) = \varphi(1)\left(\frac{1}{2}\mu + \frac{1}{4}\mu^2 + \frac{5}{32}\mu^3 + \frac{7}{64}\mu^4 + O(\mu^5)\right)$. Ponieważ $\mu(q, u) = O(q\ell^2)$ jednostajnie na $[0, 1]$, reszta kwadratowa spełnia $\mu^2 / (q\ell) = O(q\ell^3) \to 0$ jednostajnie, więc luka homodynowa dziedziczy dokładnie zarówno (2), jak i (3) z czynnikiem $\frac{\varphi(1)}{2}$.

### 2.4. Dodatniość współczynnika dolnego $K_- > 0$ w (3)
Sprawdzono każdy krok dowodu (3) z `F7e_uniform_crossover.md` (wiersze 111–128):
- Niech $A(q, u) = G(u)\ell P(u) + \pi N(u) + E(q, u)$ z $\|E\|_2 \le \varepsilon(q) \to 0$ jednostajnie oraz $M_N = \sup_{[0,1]} \pi \|N(u)\|_2 < \infty$.
- **Górna granica:** $\|A\|_2 \le \ell|G| + M_N + 1 \le \max(1, M_N+1)(1 + \ell|G|)$ dla $\varepsilon(q) \le 1$, skąd $K_+ = 2h\max(1, M_N+1)$.
- **Dolna granica w otoczeniu $U$ zer $Z_G = \{G = 0\}$ gdzie $B(u) \ge b > 0$:**
  - Rzutowania pozadiagonalne anihilują człon wiodący ($P \cdot P(\mathbf{1}-P) = 0 = (\mathbf{1}-P)P \cdot P$), więc $\|A\|_2 \ge \pi b - \varepsilon(q) \ge \frac{\pi b}{2} =: c_1 > 0$ dla $\varepsilon(q) \le \pi b / 2$.
  - Z odwrotnej nierówności trójkąta $\|A\|_2 \ge \ell|G| - M$ ($M := M_N + 1$).
  - Jawna elementarna nierówność: dla każdego $x = \ell|G| \ge 0$ zachodzi $\max(c_1, x - M) \ge \frac{c_1}{1 + M + c_1}(1 + x)$.
- **Dolna granica na zwartym dopełnieniu $[0, 1] \setminus U$ gdzie $|G(u)| \ge g_0 > 0$:**
  - Dla $q < q_0$ tak małego, że $\ell g_0 \ge \max(2M, 1)$, mamy $\|A\|_2 \ge \ell|G| - M \ge \frac{1}{2}\ell|G| \ge \frac{1}{4}(1 + \ell|G|)$.
- Stąd $K_- = 2h \min\!\left(\frac{\pi b/2}{1 + M + \pi b/2},\, \frac{1}{4}\right) > 0$ działa jednostajnie na całym $[0, 1]$ dla wszystkich $0 < q < q_0$.

---

## 3. Niezależna weryfikacja 4 zer fazowych i współczynników bez `grid.bin`

Wszystkie poniższe wyniki uzyskano skryptem `audit_f7e.py` (Python `3.12.3`, `mpmath 1.3.0`, bez `grid.bin`, bez `certify.py`, bez `python-flint`):
- **Metoda certyfikacji zer:** `mpmath.iv` (45 dps, 240-węzłowa kwadratura GL na $v \in [-\ln 2, \ln 36]$ z paddingiem $\pm 10^{-35}$, przy faktycznym błędzie kwadratury $< 10^{-54}$; dla referencyjnego `certify_phase_zeros.py` potwierdzono też budżet $\mathcal{E}_{1.2}$: max $|k|=33.13<34$, błąd GL + ogon $k \ge 32$ dla $F_0, F_0'$ wynosi $\le 1.66 \times 10^{-72} \ll 10^{-38}$).
  - Dopełnienie $[0, 1] \setminus \bigcup_{i=1}^4 [l_i, r_i]$ certyfikowane jako wolne od zer w **52 liściach `mpmath.iv`**.
  - Na każdym z 4 przedziałów $G'(u)$ ma ścisły stały znak i $G(l_i) G(r_i) < 0$ $\implies$ **dokładnie 4 proste zera na $[0, 1]$**.
- **Metoda obliczania reszt skończonych ($a_A, a_B, c_1, B_A, B_B, X$) bez `grid.bin`:**
  - Masy promieni $P_A(u), P_B(u)$ wyznaczono z dokładnej tożsamości Parsevala + transformaty Hilberta w przestrzeni $v$: $P_A + P_B = 1$, $P_B - P_A = \iint H(v) H(v') \frac{2\sin(u(e^v - e^{v'}))}{v - v'}\,\mathrm{d}v\,\mathrm{d}v'$, co **całkowicie eliminuje** potęgowy ogon $O(t^{-2})$ w przestrzeni $t$! Pozostałe całki (termiczne $b(t)$ i krzyżowe $e^{-\pi t}(1+b)$) maleją wykładniczo i wyznaczono je do 42 cyfr (zbieżność $n_{\mathrm{panel}} = 48$ vs $72$: `8.52e-43`; zgodność z bezpośrednim całkowaniem po $t \in [0, 128]$ + ogon $H(-\ln 2)^2/128$: `1.46e-13`).

### Tabela 1: Niezależna weryfikacja 4 prostych zer fazowych i współczynników asymptotycznych (bez `grid.bin`)

| # | $u_i$ (niezależnie, 60 dps) | $\|\Delta u_i\|$ vs `cert.log` | $a_i = 1/u_i$ | $\varepsilon_i$ | $G'(u_i)$ | $B_A(u_i)$ | $B_B(u_i)$ | $X(u_i)$ | $B_A+B_B$ vs dolna całka | $2\pi\|N(u_i)\|_2$ (niezależne) | `certify_phase_zeros.log` ($\pm$ rad) | $\|\Delta\|$ | $\xi_{*,i}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `0.13540374145812399135` | `1.37e-17` | `7.385320296406047` | `+1` | `-1.575858` | `0.36173042` | `0.57950210` | `-8.700e-5` | `0.94123 >= 0.94114` | **`3.6411193706`** | `3.6411194 ± 3.90e-8` | **`2.94e-8`** | `-3.47e-4` |
| 2 | `0.40599438238344005885` | `1.44e-17` | `2.463088267698131` | `-1` | `+1.156038` | `0.18217185` | `0.77478973` | `+1.802e-4` | `0.95696 >= 0.95633` | **`4.8681480107`** | `4.86814801 ± 4.25e-9` | **`7.17e-10`** | `-9.80e-4` |
| 3 | `0.67591886922730472872` | `2.04e-17` | `1.479467500505168` | `+1` | `-0.624356` | `0.07247331` | `0.90436282` | `-1.404e-4` | `0.97684 >= 0.97592` | **`5.6822794626`** | `5.68227946 ± 5.12e-9` | **`2.55e-9`** | `-1.41e-3` |
| 4 | `0.94475736007221733831` | `4.61e-18` | `1.058472833621068` | `-1` | `+0.250169` | `0.02254456` | `0.96822368` | `+6.004e-5` | `0.99077 >= 0.99008` | **`6.0835288584`** | `6.08352886 ± 3.95e-9` | **`1.64e-9`** | `-1.51e-3` |

Wszystkie 4 wartości niezależne mieszczą się **ściśle wewnątrz** certyfikowanych kul z `certify_phase_zeros.log` (które korzystały z `grid.bin` i `q_m = 2^-34`).

### Tabela 2: Bezpośrednia weryfikacja zbieżności w zerach, profilu przejścia (2) i punktów poza zerami ($s=3$, bez `grid.bin`)
- **Zbieżność w 4 zerach ($\xi = 0$, dla $q = 2^{-40}, 2^{-100}, 2^{-300}, 2^{-1000}$):** iloczyn $(\frac{\mu}{h q \ell} - 2\pi\|N(u_i)\|_2)\cdot \ell$ jest stały do 5 cyfr znaczących:
  - Root 1: `28.706, 28.707, 28.706, 28.706`,
  - Root 2: `25.672, 25.672, 25.672, 25.672`,
  - Root 3: `21.467, 21.467, 21.467, 21.467`,
  - Root 4: `17.330, 17.330, 17.330, 17.330`,
  co potwierdza bezpośrednio dokładne tempo $O(1/\ell)$ reszty w równaniu (1).
- **Profil warstwy brzegowej $u(q) = u_1 + \xi/\ell$ wokół zera 1 (równanie (2)):** dla wszystkich badanych $\xi \in \{-5, -2, \xi_{*,1}, 0, +2, +5\}$ obserwowane $\frac{\mu}{2hq\ell}$ zbiega w tempie $O(1/\ell)$ dokładnie do $\|T_1(\xi)\|_2$ (w minimum $\xi_{*,1} = -3.469 \times 10^{-4}$: przewidywanie `1.820559551`, wartości dla $2^{-100}, 2^{-300}, 2^{-1000}$ to `2.02762, 1.88958, 1.84127`, $(\mathrm{obs}-\mathrm{pred})\cdot\ell = 14.352$ stałe!). Pełne dane w `crossover_profile_root1.csv`.
- **Punkty poza zerami ($u \in \{0, 0.5, 1.0\}$, $q \in \{2^{-100}, 2^{-1000}, 2^{-10000}\}$):** 9/9 wyników zgadza się ze wszystkimi wypisanymi cyframi w `check_ir_phase.log` (maks. różnica `1.51e-8` przy $u=1, 2^{-100}$ wobec promienia Arb `2.12e-8`; przy $2^{-10000}$ różnice `2.08e-13` – `7.71e-12`).
- **Globalny skan dwustronnego oszacowania (3) na $[0, 1]$ (61 punktów + 4 przesunięte minima $\xi_{*,i}$, `uniform_two_sided_scan.csv`):**
  - $\max_{u\in[0,1]} \|N(u)\|_2 \approx 0.97998$ ($\pi\max\|N\|_2 \approx 3.0787$),
  - $\min_{u\in[0,1]} (|G(u)| + B(u)) = 0.14122 > 0$ (nigdy nie zerują się jednocześnie),
  - efektywny stosunek $K_{\mathrm{eff}}(q, u) := \frac{\mu(q, u)}{2 h q \ell (1 + \ell |G(u)|)}$ mieści się na całym $[0, 1]$ w:
    - $q = 2^{-40}$: `[1.4515, 3.3543]`,
    - $q = 2^{-100}$: `[1.1342, 3.1668]`,
    - $q = 2^{-300}$: `[0.9818, 3.0834]` (z teoretycznym dolnym kresem granicznym $\ge \min_i \frac{\pi B(u_i)}{\sqrt{1+(\pi B(u_i))^2}} \approx 0.876$ i górnym $\le 3.079$).

---

## 4. Rejestr uwag krytycznych i doprecyzowań (E1–E5)

| Waga | ID | Opis | Wpływ na twierdzenie F7e |
| :--- | :--- | :--- | :--- |
| **KRYTYCZNE** | — | **Brak (0 wykrytych luk krytycznych).** | Twierdzenie F7e (1)–(3) jest matematycznie poprawne. |
| **WZMOCNIENIE / ŚREDNIA** | **E1** | **Dowód (3) nie wymaga certyfikatu liczby zer:** `F7e_uniform_crossover.md` (w. 124–125) opiera dolne oszacowanie (3) na braku innych zer z `certify_phase_zeros.py`. Tymczasem zwartość zbioru zer $Z_G = \{u \in [0, 1] : G(u)=0\}$, ciągłość $B(u)$ i punktowy dowód $B(u) > 0$ w każdym zerze (z samego $c(u) > 0$) dowodzą (3) **czysto analitycznie**, niezależnie od liczby zer. Certyfikat 4 prostych zer jest potrzebny dopiero do twierdzenia o przejściu (2). | Wzmacnia twierdzenie (3) i usuwa zbędną zależność od `certify_phase_zeros.py`. |
| **NISKA** | **E2** | **Dokładne tempo reszty i przesunięcie minimum w warstwie brzegowej:** Reszta `o(1)` w (1) ma jawny rząd jednostajny $O(1/\ell)$, a minimum profilu $\|T_i(\xi)\|_2$ wypada w $\xi_{*,i} = -2\pi X_i/G'(u_i) \ne 0$ (nie w $\xi = 0$), osiągając wartość $\pi B(u_i) > 0$. | Uściślenie analityczne. |
| **NISKA** | **E3** | **Trzy drobne luki redakcyjne w zapisie dowodu (2)–(3):** (a) warto jawnie odnotować, że $u_i \in (0, 1)$ (wnętrze przedziału), więc $u_i + \xi/\ell \in (0, 1)$ dla zwartych $K$; (b) jawnie dopisać nierówność $\max(c_1, x-M) \ge \frac{c_1}{1+M+c_1}(1+x)$; (c) na dopełnieniu $[0,1]\setminus U$ dopisać warunek $\ell g_0 \ge \max(2M, 1)$ dla przejścia $\frac{1}{2}\ell|G| \ge \frac{1}{4}(1+\ell|G|)$. | Wyłącznie redakcyjne — wszystkie 3 kroki zachodzą bez przeszkód. |
| **NISKA** | **E4** | **Nieefektywność stałych $K_\pm, q_0$ i zakres formalizacji:** Dowód (3) jest egzystencjalny (stałe zależą od $s \ne 0$, jak zaznaczono w w. 128), a całość F7e nie jest sformalizowana w Lean 4 (plik `F7dStage4.lean` z checkpointu dotyczy F7d, nie F7e). | Zgodne z deklaracjami autorów. |
| **NISKA** | **E5** | **Niezależność od `grid.bin`:** Oryginalne `certify_phase_zeros.py` i `check_ir_phase.py` pobierały wartości całek w $q_m = 2^{-34}$ z `F7d/grid.bin`. Niniejszy audyt (`audit_f7e.py`) usunął tę zależność, potwierdzając niezależnie wszystkie 4 zera, współczynniki i profil przejścia bezpośrednio z definicji $H(v)$. | Zamyka ryzyko wspólnego `grid.bin` dla F7e. |

---

## 5. Komendy odtworzenia (Ubuntu WSL2)

```bash
cd /mnt/c/Users/krzys/Documents/horizon-information/reviews/ai/F7e_AG/20261222_021511Z

# 1. Weryfikacja sum kontrolnych artefaktów audytu
sha256sum -c SHA256SUMS

# 2. Odtworzenie niezależnej weryfikacji F7e (SymPy + mpmath/mpmath.iv, bez grid.bin i bez FLINT)
PYTHONUNBUFFERED=1 /home/krzys/envs/research/.venv/bin/python audit_f7e.py 2>&1 | tee audit_f7e.log
```
