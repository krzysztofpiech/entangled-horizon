# F8g — niezależny krytyczny audyt

Data audytu: 22.12.2026  
Zakres: `AUDIT_TASK.md` z archiwum `Horizon_F8g_Kimi_audit.zip`.

## Werdykty

| Obszar | Werdykt | Zakres werdyktu |
|---|---|---|
| Analityka F8g | **PASS** | Nie znaleziono błędu w nowym dowodzie (1)–(4), skalarnej reprezentacji kowariancji ani w logicznym zawężeniu dziedziny. Wniosek liczbowy jest warunkowy względem F7c/F8a/F8f. |
| Implementacja | **PASS** | Kod zgodny z dowodem w audytowanym zakresie; podziały, otoczenia, fizyczność i niepełne korzenie są obsługiwane konserwatywnie. |
| Reprodukcja | **PASS** | Wszystkie cztery zlecone programy zakończyły się kodem 0; wyniki numeryczne i topologiczne są zgodne z archiwum. Dodatkowe testy również przeszły. |

**Dopuszczalny wniosek:** warunkowo względem F7c, F8a i certyfikowanego świadka F8f każdy globalny minimizer Helstroma dla rozważanej rodziny leży w

\[
q\in\left(\frac3{4096},\frac{13}{4}\right),\qquad p\in(0,1),\qquad \theta\in S^1.
\]

Nie jest to dowód globalnej wartości optimum, jednoznaczności minimizera ani wynik dla plastra \(q_h\). Nie uruchamiano pełnej optymalizacji globalnej. Oryginalnych dowodów, kodu źródłowego ani manuskryptu v0.9 nie zmodyfikowano.

## 1. Integralność i środowisko

- SHA-256 archiwum wejściowego: `89d71180fec93974903a5dc85e0a8d17db2b50d4fe3a1662cede03b31e533bf1`.
- Test integralności ZIP: bez błędów.
- Główny `SHA256SUMS`: wszystkie wpisy OK.
- `F8g/SHA256SUMS`: wszystkie wpisy OK.
- Reprodukcja wykonana w kopii roboczej, bez nadpisywania źródeł wejściowych.

Środowisko audytu: Python 3.12.12, python-flint 0.9.0, NumPy 2.2.5, SciPy 1.16.2; dodatkowy harness: SymPy 1.14.0. Referencja w instrukcji: Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0. Różnice wersji nie spowodowały rozbieżności w opisanych certyfikatach.

Początkowy brak modułu `flint` usunięto przez instalację `python-flint==0.9.0`; zachowano log instalacji.

## 2. Niezależna kontrola dowodu analitycznego

### 2.1. Wierność i konwencja Fuchsa–van de Graafa

Dla centrowanych, jednomodowych fizycznych kowariancji \(S,E\), symetrycznych dodatnio określonych i spełniających \(\det S,\det E\ge1\), stosowana jest formuła

\[
F=\frac{2}{\sqrt{\Delta+\delta}-\sqrt{\delta}},\qquad
\Delta=\det(S+E),\qquad \delta=(\det S-1)(\det E-1).
\]

W konwencji próżnia \(I\), \(F\) jest **kwadratem wierności pierwiastkowej**. Dlatego dla równych priorytetów właściwe jest

\[
P_H\ge \frac{1-\sqrt{1-F}}2.
\]

Nie założono poprawności tej konwencji z tekstu: została sprawdzona z definicją czystej wierności oraz z przykładem próżnia i stanu termicznego.

### 2.2. Transformacja do względnych wartości własnych

Dla uogólnionych wartości własnych \(\lambda_1,\lambda_2>0\) pary \((E,S)\) niech

\[
x=\sqrt{\det S},\quad k=\sqrt{\lambda_1\lambda_2},\quad
L=(1+\lambda_1)(1+\lambda_2),\quad t=\frac1{x^2}.
\]

Fizyczność daje \(0<t\le\min(1,k^2)\). Bezpośrednie podstawienie i racjonalizacja dają

\[
F(t)=\frac2L\left[\sqrt{(\lambda_1+t)(\lambda_2+t)}
+\sqrt{(1-t)(k^2-t)}\right].
\]

Tożsamość została sprawdzona algebraicznie i na 1000 losowych fizycznych parach. W tej grupie maksymalna różnica pomiędzy bezpośrednią i przekształconą formułą wyniosła \(6.67\cdot10^{-16}\). Dodatkowe, źle uwarunkowane przypadki z kontrolowanym \(m\) porównywano z jawnie zadeklarowaną tolerancją zmiennoprzecinkową \(3\cdot10^{-8}\); testy losowe nie zastępują dowodu.

### 2.3. Wklęsłość, końce i nierówności (1)–(3)

Średnia geometryczna \(\sqrt{ab}\) jest wklęsła na nieujemnym kwadrancie. Oba jej argumenty w dwu składnikach \(F(t)\) są afiniczne względem \(t\), więc \(F\) jest wklęsła również po domknięciu w \(t=0\). Wartości na końcach wynoszą

\[
F(0)=\frac{4k}{L},\qquad
F(\min(1,k^2))=\frac{2\min(1,k)}{\sqrt L},
\]

co dowodzi (1). Dla \(|\lambda_i-1|\le m<1\) kontrola czynników

\[
\frac{4k}{L}=\prod_{i=1}^2\frac{2\sqrt{\lambda_i}}{1+\lambda_i}
\]

oraz rozdzielenie przypadków \(k\le1\) i \(k\ge1\) dają

\[
F\ge \frac{2(1-m)}{2-m},
\qquad
P_H\ge\frac{1-\sqrt{m/(2-m)}}2.
\]

Dla \(T=0.22508\), \(D=(1-2T)^2\), warunek \(P_H>T\) jest zapewniony przez

\[
m<\frac{2D}{1+D}=0.46428387967535934246\ldots
\]

Kod stosuje ostrą nierówność i dodatkowo sprawdza `lower > target` w arytmetyce przedziałowej.

### 2.4. Ostrość i przypadki brzegowe

Dla \(E=I\), \(S=I/(1-m)\) zachodzi równość

\[
F=\frac{2(1-m)}{2-m}.
\]

Jest to ostrość ograniczenia wierności na klasie wszystkich fizycznych kowariancji spełniających warunek względny. Nie jest to dowód osiągalności w rodzinie Horizon ani ostrości oszacowania \(P_H\).

W tym przykładzie \(E\) opisuje próżnię, a \(S\) stan termiczny. Dokładny błąd Helstroma wynosi \(P_H=F/2\), natomiast Fuchs–van de Graaf daje \((1-\sqrt{1-F})/2\). Dla \(m=0.1\) są to odpowiednio około \(0.47368421\) i \(0.38529213\), co bezpośrednio potwierdza nieostrość drugiego oszacowania.

- \(m=0\): \(F=1\), \(P_H=1/2\);
- \(m\to1^-\): obie dolne granice dążą do zera;
- założenie \(m<1\) jest istotne i jest wymuszane przez test progowy.

### 2.5. Skalarna reprezentacja kowariancji

Niezależna kontrola z macierzy \(T_j=(I_jI+M)/\sqrt{I_j}\), rotacji \(R=\cos\theta I+\sin\theta U\) oraz konstrukcji \(K+K^T\) potwierdziła:

\[
S=s_0I+s_zZ+s_xX,\qquad
s_z+i s_x=2gC\left[p e^{-2i\theta}+1-p\right],
\]

oraz współczynniki \(a,b,c,d\) i znak każdego składnika \(E\) z sekcji 3 dowodu. Człon antysymetryczny znika po symetryzacji. Normalizacja wag \(p\) i \(1-p\) jest zgodna z macierzową konstrukcją F8f.

Oprócz 40 przedziałowych porównań punktowych z kodu źródłowego wykonano własną kontrolę symboliczną. Po uwzględnieniu \(r_p^2=p\), \(r_q^2=q\), \(c^2+s^2=1\) i dodatnich \(I_A,I_B\) wszystkie cztery elementy różnicy macierzowej i skalarnej postaci \(E\) redukują się dokładnie do zera. Dla \(p=0\) i \(p=1\) otrzymano \(E=S\).

### 2.6. Kierunek nierówności (4) i otoczenia

Po racjonalizacji

\[
F=2\frac{\sqrt{\Delta+\delta}+\sqrt\delta}{\Delta}.
\]

Ta postać maleje względem \(\Delta\) i rośnie względem \(\delta\). Zatem górne otoczenie \(\Delta_U\), dolne granice \(d_S,d_E\) oraz fizyczność \(\det S,\det E\ge1\) dają poprawną dolną granicę:

\[
\delta_L=(d_S-1)(d_E-1)\ge0,\qquad
F\ge2\frac{\sqrt{\Delta_U+\delta_L}+\sqrt{\delta_L}}{\Delta_U}.
\]

Wykonano 1000 losowych kontroli tej nierówności, w tym przypadek równości dla dokładnych \(\Delta,\delta\).

Całki diagonalne \(I_A,I_B,U_A,U_B\) są ogonami nieujemnych gęstości, malejącymi względem \(q\), więc łączenie oszacowań z końców jest dozwolone. Dla \(C\) kod używa bezpośredniego otoczenia panelu i słusznie nie zakłada monotoniczności. Funkcja \(p(1-p)\) jest obliczana dokładnie na końcach, z maksimum \(1/4\), gdy przedział zawiera \(1/2\). Faza jest traktowana jako pełny przedział okresowy.

## 3. Kontrola implementacji

Nie stwierdzono błędu mogącego wzmocnić wniosek ponad uzasadniony zakres.

- `q_screen.py` dzieli wyłącznie nierozstrzygnięte przedziały; po każdej serii sprawdza dokładne pokrycie końców i styków.
- `mu_bound` może użyć minimum dwóch niezależnie poprawnych granic. Konserwatywny fallback `e=2` nie może spowodować fałszywej certyfikacji; ogólne przechwytywanie wyjątków utrudnia jednak diagnostykę nieoczekiwanych błędów.
- `scalar_fidelity.py` realizuje wzory z poprawnymi kierunkami otoczeń i osobnym traktowaniem końców \(p\).
- `replay_strip.py` odtwarza dokładne wymierne podziały z topologii gzip, przelicza wszystkie certyfikaty Arb i porównuje kolejkę oczekującą, ukończone korzenie oraz liczniki.
- Nieukończone korzenie i komórki oczekujące nie są traktowane jako certyfikowane. W szczególności dolna granica UV dotyczy tylko odwiedzonych liści.

Surowych dzienników JSONL nie ma w archiwum. Nie można ponownie obliczyć ich skrótów z oryginalnych bajtów; zapisane skróty pozostają niezweryfikowanymi metadanymi. Nie jest to błąd replay: zgodnie z instrukcją kompaktowa topologia wystarcza do odtworzenia wszystkich podziałów i certyfikatów.

## 4. Rzeczywiście wykonane testy

### 4.1. Zlecone programy

| Test | Wynik | Czas zewnętrzny |
|---|---|---:|
| `q_screen.py` | 119 ewaluacji, 84 liście, 35 podziałów | 3,283 s |
| `verify_scalar.py` | 40/40 zgodnych przedziałowo par | 3,382 s |
| `replay_strip.py IR` | 100 000 operacji, kod 0 | 4,610 s |
| `replay_strip.py UV` | 100 000 operacji, kod 0 | 4,458 s |

Łączny czas tych czterech testów: **15,733 s**.

Wyniki `q_screen`:

- IR: 44 liście, \(P_H\ge0.24063956439696826614\);
- UV: 40 liści, \(P_H\ge0.22813994253425666170\).

Wyniki replay IR:

- 50 001 podziałów i 49 999 certyfikowanych liści;
- 49 419 liści przez wierność, 580 przez screening względny;
- 3 ukończone korzenie, 6 oczekujących komórek, 4 nierozpoczęte korzenie;
- dolne granice ukończonych korzeni:
  - \(0.22508965817183771209143399697811614\),
  - \(0.22508226667832156871831178030535162\),
  - \(0.22508007435160029298584554069358104\);
- zgodny skrót topologii: `42c09fb083e51c4d605eb29e3731f09dd2bb2aef9bda651ca9431a3ca9790fa7`.

Wyniki replay UV:

- 50 005 podziałów i 49 995 certyfikowanych liści;
- 48 355 liści przez wierność, 1640 przez screening względny;
- **zero ukończonych korzeni**, 11 oczekujących komórek, 3 nierozpoczęte korzenie;
- najniższa granica tylko dla odwiedzonych liści: \(0.22508037563220537052503644518323346\);
- zgodny skrót topologii: `948368b949d70458373f3525582a4a85f3108492345ce10194727e827740e519`.

Wszystkie pola numeryczne i topologiczne odtworzonych JSON są zgodne z wzorcami. Porównanie pomija wyłącznie `seconds` i `raw_journal_sha256`; JSON `q_screen_leaves.json` jest zgodny w całości.

### 4.2. Dodatkowa kontrola F8a

Uruchomiono krótki `F8a/F8_tail_certificate.py`; zakończenie kodem 0 w 0,517 s. Odtworzone wartości:

- \(M(16)=0.003915535674383494\) z zapisanym promieniem przedziału;
- IR: \(\mu\le0.045619077715045397813\), \(P_H\ge0.42192818192835880726\);
- UV: \(\mu\le0.28350351624441062\), \(P_H\ge0.27499646374020713\).

Jest to reprodukcja implementacji, **nie pełny niezależny audyt** analitycznych oszacowań F7c/F8a, z których korzysta ten certyfikat.

### 4.3. Własny niezależny harness

Końcowy przebieg zakończył się **PASS** w 0,734 s:

- 1000 losowych fizycznych par \(S,E\): formuła bezpośrednia, transformacja i granica końcowa;
- 1000 przypadków z kontrolowanym \(m\): nierówności (2), (3) i Fuchs–van de Graaf;
- 1000 kontroli nierówności (4);
- przypadki \(m=0\), bliskie 1 oraz przykład ostrości;
- symboliczna zgodność skalarnej i macierzowej kowariancji;
- czyste sektory \(p=0,1\).

Ziarno generatora: `20261222`. Logi `06a`–`06f` dokumentują wyłącznie kolejne poprawki własnego harnessu: fizyczność generatora, tolerancję zmiennoprzecinkową, relacje symboliczne i serializację JSON. Nie są to niepowodzenia kodu F8g. Końcowy wynik jest w `log_06_niezalezne_testy.txt` i `niezalezne_testy_f8g.json`.

Łączny zarejestrowany czas wszystkich udanych testów wyniósł około **16,99 s**; nawet po doliczeniu nieudanych przebiegów własnego harnessu pozostaje poniżej 24 s, czyli znacznie poniżej limitu pięciu minut.

## 5. Dokładne pokrycie i zależność końcowego wniosku

Niezależna kontrola styków potwierdziła ciągłość następującego łańcucha:

1. F8a: ogony poniżej \(2^{-34}\);
2. q-screen: \([2^{-34},1/4096]\);
3. trzy ukończone korzenie IR: \([1/4096,3/4096]\);
4. q-screen: \([13/4,16]\);
5. F8a: ogony powyżej 16.

Wszystkie te obszary mają dolną granicę \(P_H\) powyżej progu \(0.22508\). Certyfikowany świadek F8f daje natomiast

\[
P_H<0.225071591802364
\]

i znajduje się wewnątrz pozostawionego przedziału. Czyste sektory \(p=0,1\) dają \(E=S\) i \(P_H=1/2\), więc również nie mogą zawierać globalnego minimizera przy tym świadku.

Warunki zewnętrzne, których nie przedstawiam jako ponownie udowodnionych w całości w ramach F8g:

- **F7c:** panele widmowe, kwadratury, promienie Cauchy’ego, budżety błędów i przedział \(q_h\);
- **F8a:** fizyczne wykluczenie ogonów, czystych sektorów, ciągłość i kompaktowość;
- **F8f:** poprawność certyfikowanego świadka oraz jego kontroli numerycznej.

Niepełny replay UV nie rozszerza certyfikowanej dziedziny. Nie wykonano pełnej optymalizacji globalnej, pełnego skanu plastra \(q_h\) ani dowodu jednoznaczności. Wynik dotyczy wyłącznie zawężenia dziedziny poszukiwania.
