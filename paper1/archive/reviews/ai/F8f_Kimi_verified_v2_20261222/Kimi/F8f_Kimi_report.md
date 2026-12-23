# F8f-Kimi — niezależny krytyczny audyt matematyczno-numeryczny

Data audytu: 22.12.2026. Zakres: dowód F8f, mała implementacja Arb i lokalny mechanizm checkpointów. Nie wykonano pełnej optymalizacji globalnej ani pełnego F7c.

## 1. Werdykty

| Obszar | Werdykt | Zakres werdyktu |
|---|---|---|
| **Dowód matematyczny** | **PASS — warunkowo względem F7c** | Reprezentacja mieszaniny, dokładny drugi moment, ograniczenie (A), interpolacja (B), świadki normy śladowej i korekta ogona są poprawne przy jawnie zapisanych założeniach. Nie znaleziono kontrprzykładu ani błędu znaku. |
| **Implementacja** | **PASS dla ograniczonego prototypu** | Kod odpowiada dowodowi i nie akceptuje niespełnionych testów jako certyfikatów. Wypisano ograniczenia produkcyjne: niekompletna obsługa wyjątków narożników i niesprawdzanie fingerprintów przez samodzielny weryfikator. |
| **Reprodukcja** | **PASS** | Wszystkie zlecone małe testy wykonano i odtworzono kluczowe liczby. Łączny czas obliczeń, z powtórzeniami harnessu: **46.737 s**, poniżej 5 minut. |

Nie jest to werdykt o pełnej globalności optimum, jednoznaczności, pokryciu całego plastra q_h ani niezależnym ponownym dowodzie F7c. Metoda nadaje się do wykorzystania w przyszłym certyfikatorze po uwzględnieniu ograniczeń z sekcji 7.

## 2. Integralność pakietu i środowisko

- Archiwum wejściowe SHA-256: `168c38725fe78a47915ace26cbd47f04330660b45536a7911ba536c59776cd9f`.
- Test ZIP: brak błędów.
- Główny `SHA256SUMS`, `F8f/SHA256SUMS` i `local_test/SHA256SUMS`: wszystkie wpisy OK.
- Obliczenia wykonano w kopii pakietu. Oryginalny dowód i manuskrypt v0.9 nie zostały zmienione.
- Środowisko: Python 3.12.12, python-flint 0.9.0, NumPy 2.2.5, SciPy 1.16.2.
- Środowisko referencyjne: Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0. Różnice wersji nie wpłynęły na sparsowane wyniki JSON.

## 3. Audyt dowodu

### 3.1 Mieszanina przemieszczeń i konwencja kowariancji

Przy konwencji próżnia \(V=I\) funkcja Wignera centrowanego stanu Gaussa jest gaussowską gęstością o macierzy kowariancji odwrotnej do \(V\), z dokładnością do standardowej normalizacji. Przemieszczenie stanu przesuwa środek funkcji Wignera. Splot z niezależną gaussowską zmienną przemieszczenia dodaje jej kowariancję do kowariancji stanu. Dlatego dla ustalonego czystego ziarna \(\Gamma\), \(\det\Gamma=1\), oraz

\[
B(z)=V(z)-\Gamma>0
\]

na całej komórce zachodzi lokalnie

\[
\rho(V(z))=\int g_{B(z)}(x)D(x)\rho(\Gamma)D(x)^\dagger\,dx.
\]

To wystarcza bez globalnej dodatniej funkcji Glaubera P. Wybór \(\Gamma=V(z_0)/\sqrt{\det V(z_0)}\) daje czyste ziarno, a dodatnia określoność \(B\) jest osobnym testem lokalnym. Nie jest ogólną własnością wszystkich kowariancji Rindlera.

Oddzielne ziarna dla dwóch hipotez są dozwolone: ograniczenie normy każdej pochodnej wykonuje się osobno, a dopiero potem sumuje. Ziarno musi być stałe podczas różniczkowania. Gdyby \(\Gamma\) zależało od parametru, pominięcie jego pochodnych byłoby błędem; kod tak nie robi.

Na zwartej komórce warunki \(V\in C^2\), ścisła dodatnia określoność \(B\) i ograniczone \(B',B''\) zapewniają dominację potrzebną do różniczkowania pod całką, również w normie śladowej. W implementacji symetryczna macierz 2×2 jest dodatnio określona, gdy \(B_{00}>0\) i \(\det B>0\); oba warunki są sprawdzane przez Arb.

### 3.2 Dokładny drugi moment i nierówność (A)

Dla standardowej gęstości Gaussa o kowariancji \(B\), z

\[
A=B^{-1/2}B'B^{-1/2},\qquad H=B^{-1/2}B''B^{-1/2},\qquad Z=B^{-1/2}x,
\]

niezależne różniczkowanie daje

\[
\ell'=\frac12(Z^TAZ-\operatorname{tr}A)
\]

oraz

\[
\frac{g''}{g}=\ell''+(\ell')^2
=\frac12(Z^THZ-\operatorname{tr}H)
+\frac14\left[(Z^TAZ-\operatorname{tr}A)^2-4Z^TA^2Z+2\operatorname{tr}A^2\right].
\]

W bazie diagonalizującej \(A\) drugi składnik jest

\[
\sum_i\frac{a_i^2}{4}H_4(Z_i)+
\sum_{i<j}\frac{a_ia_j}{2}H_2(Z_i)H_2(Z_j).
\]

Ponieważ \(H_2(x)=x^2-1\), \(H_4(x)=x^4-6x^2+3\), a \(\mathbb E H_j^2=j!\), składniki diagonalne dają \(3\operatorname{tr}A^4/2\), składniki krzyżowe \(\frac12[(\operatorname{tr}A^2)^2-\operatorname{tr}A^4]\). Pierwszy składnik, chaos rzędu 2, jest ortogonalny do chaosu rzędu 4 i daje \(\operatorname{tr}H^2/2\). Zatem dokładnie

\[
\mathbb E[(g''/g)^2]
=\frac{\operatorname{tr}H^2}{2}
+\frac{(\operatorname{tr}A^2)^2}{2}
+\operatorname{tr}A^4.
\]

Nie zakłada się przemienności \(A\) i \(H\); wystarczy ortogonalność rzędów chaosu. Następnie

\[
\operatorname{tr}A^4\le(\operatorname{tr}A^2)^2,
\qquad
\|\partial_t^2\rho\|_1
\le\int g|g''/g|\,dx
\le\sqrt{\mathbb E[(g''/g)^2]}
\le M_t.
\]

Jest to dokładnie ograniczenie (A). Nie ma w nim wymiaru obciętej bazy Focka. Ślady w kodzie można liczyć jako \(\operatorname{tr}[(B^{-1}D)^2]\), ponieważ macierz \(B^{-1}D\) jest podobna do \(B^{-1/2}DB^{-1/2}\); pierwiastek macierzowy nie musi być obliczany przedziałowo.

Niezależny test dla nieprzekątnych, nieprzemiennych macierzy 2×2 dał:

- maksymalny błąd niezależnego różniczkowania skończonego: \(1.16\times10^{-8}\);
- kwadratura Gaussa–Hermite’a: \(0.11860511999999998\);
- wzór dokładny: \(0.11860512\);
- błąd bezwzględny: \(1.39\times10^{-17}\);
- oszacowanie (A) było powyżej dokładnego momentu o \(0.00814088\).

### 3.3 Interpolacja wieloliniowa i współczynnik 1/32

W jednej współrzędnej liniowy błąd interpolacji jest ograniczony przez

\[
\frac{\Delta_i^2}{8}\sup\|\partial_i^2D\|.
\]

Każdy operator interpolacji \(L_i\) jest kontrakcją w normie supremum. Teleskopowanie po współrzędnych dowodzi (B) bez pochodnych mieszanych. Dla \(D=\rho_E-\rho_S\) oraz \(P_H=1/2-\|D\|_1/4\), wypukłość normy śladowej daje

\[
P_H(z)\ge\min_{\rm corners}P_H-
\sum_i\frac{\Delta_i^2}{32}(M_i(E)+M_i(S)).
\]

Współczynnik \(1/32=1/(8\cdot4)\) jest poprawny. Przykład skalarny \(D(p,t)=p(1-p)+2t(1-t)\) na kwadracie jednostkowym nasyca obie jednowymiarowe reszty jednocześnie: błąd w centrum i oszacowanie wynoszą \(0.75\). Pokazuje to, że stała Greena nie jest artefaktem implementacji.

Różne wspólne ramy symplektyczne na narożnikach są dozwolone, ponieważ zapisuje się tylko skalarne ograniczenia \(P_H\). Nie interpoluje się macierzy gęstości przedstawionych w różnych bazach. Interpolowana macierz różnicy żyje w jednej wspólnej przestrzeni Hilberta. Uwzględnienie całego przedziału q w każdym narożniku i dodanie reszty q jest konserwatywne, nawet jeśli powoduje podwójne oszacowanie części błędu.

### 3.4 Górny świadek normy i ogon Focka

Dla surowego bloku parzystości \(D\), dowolnych zmiennoprzecinkowych \(Q,\Lambda\) traktowanych jako dokładne ziarna binarne:

\[
\|D\|_1\le\sum_j|\Lambda_j|\|Q_j\|_2^2+
\sqrt{n_{\rm block}}\|D-Q\Lambda Q^T\|_F.
\]

To zwykła nierówność trójkąta, nierówność Höldera dla śladu i \(\|R\|_1\le\sqrt n\|R\|_F\). Nie wymaga ortogonalności Q ani poprawności numerycznej diagonalizacji. Cała reszta i wszystkie iloczyny są obejmowane przez Arb, więc nie ma ukrytej utraty korelacji.

Ogon fotonowy wynika z Chernoffa dla funkcji tworzącej liczbę fotonów stanu Gaussa. W kodzie zmiennoprzecinkowe \(t\) jest jedynie wyborem świadka; sama wartość ograniczenia i warunek dodatniości czynników są przeliczane w Arb. Dla niezależnego stanu termicznego test dał dokładny ogon \(9.04377\times10^{-8}\) i oszacowanie Chernoffa \(7.72383\times10^{-7}\), zgodnie z kierunkiem nierówności.

Gentle projection daje dla nieznormalizowanej kompresji

\[
\|\rho-\Pi_N\rho\Pi_N\|_1\le2\sqrt{\tau_N},
\qquad \tau_N\ge1-\operatorname{tr}(\Pi_N\rho\Pi_N).
\]

Po zsumowaniu dwóch hipotez korekta błędu Helstroma wynosi \((\sqrt{\tau_E}+\sqrt{\tau_S})/2\). Nie ma założenia, że obcięta macierz ma ślad 1; używana jest surowa kompresja. Testy losowych czystych stanów nie wykazały naruszenia gentle projection, a rzutowanie różnicy nie zwiększyło normy śladowej w żadnym teście.

### 3.5 Dolny świadek i górne ograniczenie swobodnego P_H

Dla \(W=Q\operatorname{sign}(\Lambda)Q^T\) oraz \(e\ge\|Q^TQ-I\|_F\):

\[
\|W\|_{op}\le\|Q^TQ\|_{op}\le1+e,
\qquad
\|D\|_1\ge\frac{\operatorname{tr}(WD)}{1+e}.
\]

Nierówność pozostaje prawdziwa także dla ujemnego śladu, bo wtedy dolna granica jest ujemna. Surowa kompresja nie zwiększa nieskierowanej normy śladowej, więc przy dolnym ograniczeniu normy nie potrzeba korekty ogona. Kierunek jest właściwy dla **górnego** ograniczenia \(P_H\). Trzydzieści niezależnych testów z celowo nieortonormalnymi kolumnami Q potwierdziło obie strony bracketów.

## 4. Zgodność implementacji z dowodem

### `check_remainder.py`

- Automatyczne serie Arb rzędu 2 poprawnie zwracają \(V'\) i \(V''=2[V]_2\).
- Ziarna są ustalone w centrum komórki i algebraicznie normowane do \(\det\Gamma=1\).
- `frob2` realizuje ślad podobny do białej macierzy z dowodu.
- Test \(B_{00}>0,\det B>0\) jest wystarczający dla symetrycznej macierzy 2×2.
- Reszta sumuje obie hipotezy i wszystkie współrzędne ze współczynnikiem \(1/32\), z zaokrągleniem na zewnątrz.
- Testy sztucznego \(B<0\) i \(B\) nieokreślonego zostały odrzucone.

### `check_corners.py`

- Wspólna diagonalizacja i dodatkowe skalowanie zachowują symplektyczność; wybór skali z floatów nie wpływa na dowodliwość.
- Widmo zmiennoprzecinkowe jest tylko świadkiem. Pełna reszta Frobeniusa jest przedziałowa.
- Ogon i gentle projection mają właściwy znak dla dolnego ograniczenia błędu.
- Cały przedział q jest wspólny dla narożników, co uzasadnia ich buforowanie.

### `check_witness.py`

- Norma operatorowa W jest ograniczona przez błąd Grama bez zakładania ortogonalności.
- Brak korekty ogona jest uzasadniony kontrakcyjnością kompresji i kierunkiem nierówności.
- Warunek końcowy jest sprawdzany jako ścisła nierówność Arb.

### `adaptive_f8f.py` i `verify_checkpoint.py`

- Podział przez `Decimal` zachowuje wspólny, dokładny punkt środkowy; nie znaleziono luki ani nakładania komórek.
- Drzewo wymaga wszystkich dzieci, zabrania osieroconych węzłów i odrzuca niezgodne ramki.
- Zapis używa pliku tymczasowego, `fsync`, atomowego `os.replace` i `fsync` katalogu.
- Wznowienie sprawdza fingerprinty kodu i parametrów, buforuje narożniki wspólne dla całego q i zachowuje deterministyczną kolejność.
- Samodzielny weryfikator przelicza rekombinację zapisanych dolnych granic i reszt. Nie przelicza surowych narożników — ograniczenie jest jawnie opisane.

## 5. Rzeczywiście wykonane testy

### 5.1 Zlecona reprodukcja

| Test | Rezultat | Czas [s] |
|---|---|---:|
| `check_remainder.py` | PASS | 3.113 |
| `check_corners.py` | PASS | 5.693 |
| `check_witness.py` | PASS | 3.638 |
| `check_latest_cell.py` | PASS | 4.329 |
| checkpoint po 3 krokach | 3 split, 4 pending, 8 corners | 6.154 |
| wznowienie | 8 certified, 7 split, 0 pending/unresolved, 15 corners | 5.835 |
| `verify_checkpoint.py` | PASS | 0.597 |

Kluczowe odtworzenia:

- swobodny świadek: \(P_H<0.22507159180236305942\), zgodnie z wymaganym progiem;
- komórka 82400: \(P_H>0.225743631538364712284471481113\);
- mały prostokąt: \(P_H>0.22508421259436984570579814590994739\);
- 8 certyfikowanych liści, 0 nierozstrzygniętych, 15 narożników.

Pliki `remainder_results.json`, `corner_results.json`, `witness_result.json`, `latest_cell.json` i końcowy stan są identyczne z referencją jako sparsowane JSON. Podsumowanie adaptacyjne różni się oczekiwanie tylko czasem i liczbą iteracji bieżącego wznowienia: 12 zamiast 15 w nieprzerwanym przebiegu; suma 3+12 daje ten sam stan.

### 5.2 Niezależne małe testy

| Kontrola | Wynik |
|---|---|
| Drugi moment dla nieprzekątnej macierzy 2×2 | PASS; błąd kwadratury \(1.39\times10^{-17}\) |
| Ostrość stałej interpolacji | PASS; błąd = granica = 0.75 |
| 30 bracketów normy śladowej | PASS; wszystkie górne ≥ dokładna, wszystkie dolne ≤ dokładna |
| Gentle projection i kompresja | PASS |
| Termiczny ogon Chernoffa | PASS; granica powyżej dokładnego ogona |
| Ujemne/nieokreślone B | Oba przypadki odrzucone |
| 100 serializacji kul Arb | Zachowane otoczenie przy ponownym odczycie |
| Usunięty węzeł, zmieniona ramka, zaniżony lower, zmieniona reszta | Wszystkie odrzucone |
| Dokładna suma pól liści | Równa polu prostokąta ROOT |

Podczas przygotowania niezależnego harnessu dwukrotnie wykryto i poprawiono błędy samego harnessu: najpierw błędnie zapisany współczynnik przykładu skalarnego, potem nieprawidłowy typ danych testu Arb. Oba pierwotne logi zachowano; nie były to niepowodzenia metody F8f. Końcowy zestaw `independent_checks.json` ma `all_passed=true`.

### 5.3 Checkpointy i przypadki negatywne

Oprócz zleconego graceful stop wykonano rzeczywisty `SIGKILL` po zapisaniu jednego narożnika, gdy korzeń był jeszcze pending:

- kod zakończenia zabitego procesu: `-9`;
- częściowy checkpoint przeszedł walidację;
- wznowienie zakończyło się kodem 0;
- końcowy stan był identyczny z referencyjnym: 8 liści, 15 narożników, zero pending/unresolved.

To potwierdza odporność na nagłe zabicie procesu w testowanym punkcie, nie dowodzi zachowania każdego systemu plików przy utracie zasilania.

## 6. Wykryte ograniczenia implementacji

1. **Nieobsługiwane wyjątki narożników.** `try/except` obejmuje `cr.calc`, ale nie późniejsze wywołania `cc.corner`. Niepowodzenie diagonalizacji, dodatniości czynnika ogona lub inny wyjątek narożnika może przerwać program zamiast wywołać podział/fallback. Jest to problem odporności, nie mechanizm fałszywej akceptacji.
2. **Samodzielny weryfikator nie sprawdza `source_hashes`.** Test celowo zmienionego skrótu `certify.py` przeszedł `verify_checkpoint.py`, ale został odrzucony przy wznowieniu. Produkcyjny weryfikator powinien stosować tę samą kontrolę metadanych co resume.
3. **Zakres weryfikatora.** Nie przelicza on surowych narożników, widmowych paneli ani reszt z danych wejściowych. Weryfikuje spójność zapisanej struktury i arytmetykę rekombinacji.
4. **Brak blokady współbieżnej.** Jeden plik stanu nie powinien być współdzielony przez równoległe procesy; atomowy zapis nie zapobiega nadpisaniu stanu przez dwa niezależne uruchomienia.
5. **Warunek `assert`.** Dowodliwe testy zależą od asercji, dlatego uruchamianie z `python -O` jest niedozwolone. Pakiet dokumentuje to poprawnie.
6. **Metadane środowiska.** Fingerprinty obejmują źródła i prep.csv, ale nie wersje Pythona, NumPy, SciPy i FLINT. Bieżąca reprodukcja była zgodna mimo różnic wersji, lecz produkcyjny manifest powinien je rejestrować.

Żadne z tych ograniczeń nie unieważnia wykonanych lokalnych certyfikatów. Przed integracją produkcyjną należy usunąć przynajmniej punkty 1–3.

## 7. Założenia F7c, których nie zrewidowano

Nie powtarzano pełnego F7c. Werdykt F8f jest warunkowy względem:

- kowariancji i definicji widmowych F7b/F7c oraz samego przedziału q_h;
- normalizacji Parsevala i regularizowanej różnicy mas;
- błędów kwadratury Gaussa–Legendre’a i oszacowań na elipsie Bernsteina;
- paneli Taylora, promieni Cauchy’ego, błędów pochodnych i ogonów powyżej 16;
- poprawności implementacji `F7c/certify.py` i biblioteki python-flint;
- standardowej, wcześniej stosowanej reprezentacji Focka stanu Gaussa.

Sprawdzono ich użycie w F8f, nie ponowny pełny dowód tych budżetów. Nie wykonano też niezależnej weryfikacji literatury ani priorytetu publikacyjnego lematu.

## 8. Otwarte problemy i dopuszczalny wniosek

- [ ] Obsłużyć niepowodzenia narożników przez podział lub jawny `unresolved`.
- [ ] Dodać kontrolę fingerprintów do samodzielnego weryfikatora.
- [ ] Dodać blokadę stanu albo zakazać współbieżnego użycia tego samego pliku.
- [ ] Rejestrować wersje bibliotek w manifeście certyfikatu.
- [ ] Przy produkcyjnym użyciu zachować surowe dane potrzebne do pełnego przeliczenia narożników.
- [ ] Osobno zweryfikować pełne pokrycie domeny; niniejszy audyt go nie sprawdza.
- [ ] Nie wyprowadzać globalności ani jednoznaczności z lokalnego świadka i ośmiu liści.

**Wniosek:** nowe twierdzenie o ograniczeniu drugiej pochodnej macierzy gęstości w normie śladowej jest poprawne, a oszacowanie błędu interpolacji ma właściwy współczynnik i kierunek. Implementacja poprawnie realizuje metodę w testowanym zakresie. Nadaje się do dalszego certyfikatora warunkowo względem F7c, po wzmocnieniu obsługi błędów i weryfikacji artefaktów. Nie stwierdzono błędu matematycznego ani fałszywego certyfikatu.

## 9. Reprodukcja i artefakty

Logi `log_01`–`log_10` zawierają rzeczywiście wykonane polecenia i wyniki. `independent_checks.py` oraz `forced_resume_test.py` są dodatkowymi, niezależnymi kontrolami. Nie zastosowano żadnej poprawki do oryginalnych źródeł F8f/F7c, dowodu ani manuskryptu; nie ma zatem osobnego katalogu poprawek.

Podstawowa sekwencja odpowiada instrukcji AUDIT_TASK.md. Dodatkowe testy uruchomiono z tym samym `PYTHONPATH`, jednym wątkiem BLAS i zmienną `F8F_ROOT` wskazującą kopię roboczą. Pełna optymalizacja globalna nie była uruchamiana.
