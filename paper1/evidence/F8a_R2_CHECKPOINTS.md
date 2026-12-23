# F8a R2 — zapis postępów i wznowienie replayu

**Wniosek.** Rekomenduję użycie [replay.py](replay.py) po pomyślnej krótkiej próbie na maszynie docelowej i sprawdzeniu miejsca na dysku. W teście po wymuszonym przerwaniu zachowało się sześć ukończonych korzeni. Po wznowieniu kontroler przeliczył tylko siódmy. Wszystkie 1040 wierszy zgadza się bajt w bajt z wcześniejszym R2. **Pełnego replayu nie uruchamiano.** Globalne minimum, wynik certyfikacji i czas pełnego przebiegu są nadal nieznane.

## Krótka próba na maszynie docelowej

Polecenia należy wykonać z katalogu F8a_R2. Wymagane są Linux z lokalnym systemem plików, Python od 3.11 (biblioteka standardowa) oraz GCC z OpenMP. [Sprawdzona kompilacja](checkpoint_logs/build.log) używała Linux x86-64, GCC 14.2 i Pythona 3.12.14. Zachowaj dokładnie ten sam plik wykonywalny przez cały przebieg.

```bash
sha256sum -c SHA256SUMS
g++ -O2 -std=c++17 -fopenmp -fno-fast-math -frounding-math -ffp-contract=off \
    -Wall -Wextra certify_qh_slab_r2.cpp -o certify_qh_slab_r2
python3 replay.py start ../r2-proba --limit 4 --jobs 2
python3 replay.py status ../r2-proba
python3 replay.py resume ../r2-proba --limit 2 --jobs 1
```

W [wykonanej próbie](checkpoint_logs/example.log) każde z trzech poleceń Pythona zakończyło się oczekiwanym **kodem 3**. Po wznowieniu było sześć zatwierdzonych korzeni. W powłoce z `set -e` obsłuż ten kod jawnie. Katalog `../r2-proba` musi być nowy. Do właściwych obliczeń wybierz osobny, trwały katalog. Przekieruj stdout i stderr do logu **poza** katalogiem stanu. Warto dopisywać kolejne sesje do tego samego logu i zachowywać ich kody wyjścia.

* `start` zakłada katalog i zapisuje manifest. `resume` otwiera istniejący stan, sprawdza jego zawartość i pomija zweryfikowane korzenie. `status` odczytuje stan bez zapisu, również w trakcie pracy. Taki odczyt może nie obejmować ostatniego zapisu.
* Dla `start` i `resume` wybierz jeden zakres. `--limit N` oznacza najwyżej N kolejnych brakujących korzeni. `--roots 0,500,1862` wybiera konkretne indeksy. Dopiero jawne `--all` zleca wszystkie pozostałe korzenie. Zakres podajesz przy każdym wznowieniu. Liczbę równocześnie pracujących procesów `--jobs` można zmieniać.
* Domyślnie program używa sąsiednich plików `certify_qh_slab_r2` i `qh_slab_inputs_r2.bits`. Przy innych lokalizacjach podaj `--worker` i `--bits` również przy `status` oraz `resume`.
* `WORK` oznacza rozpoczęcie obliczeń. `SAVED` potwierdza trwały zapis. `CHECKED` podaje identyfikator przebiegu, odzyskane liczniki i minimum zapisanej części. Liczba korzeni nie jest miarą pozostałego czasu. Koszty poszczególnych korzeni bardzo się różnią.

| Kod kontrolera | Znaczenie |
|---|---|
| 0 | Pełny ślad istnieje i przeszedł kontrole spójności oraz pokrycia. |
| 3 | Stan częściowy lub brak zatwierdzonego śladu końcowego. |
| 2 | Błąd parametrów, stanu, blokady, obliczeń lub operacji na plikach. Sprawdź stderr. |
| 130 / 143 | Obsłużone przerwanie SIGINT / SIGTERM. Po SIGKILL proces nie może wypisać podsumowania. |

## Jak odzyskać stan

1. Po Ctrl+C, nagłym zatrzymaniu lub restarcie użyj `status` na tym samym katalogu. Zatrzymanie procesu w środku korzenia wymaga powtórzenia tego korzenia. Przy wielu procesach utrata pracy obejmuje najwyżej jeden niezatwierdzony korzeń na aktywny proces. Rozpoczętego dawnym interfejsem monolitycznym przebiegu nie da się wznowić z jego logu.
2. Jeśli stan jest poprawny, użyj `resume` z wybranym zakresem. Po przerwaniu samego scalania wystarczy `resume` nawet z `--limit 1`. Przy komplecie korzeni program ponowi wyłącznie finalizację. Gotowy ślad zostanie ponownie sprawdzony bez nadpisania.
3. Przy błędzie nośnika, niezgodności danych lub kodu najpierw zatrzymaj zapis i zachowaj kopię katalogu. Przywróć dokładną kompilację i środowisko lub zaufaną kopię stanu z tego samego przebiegu. Jeśli uszkodzenie dotyczy jednego pliku `root-XXXX.ckpt` i nie ma jeszcze `leaves.tsv`, można po zabezpieczeniu kopii przenieść wyłącznie ten plik poza katalog i ponownie obliczyć jego indeks. Nie poprawiaj ręcznie sum ani rekordów.
4. Brak manifestu po przerwanym tworzeniu katalogu wymaga nowego katalogu. Nie mieszaj wyników z różnych przebiegów. Błędny ślad końcowy blokuje wznowienie. W takim przypadku zbadaj przyczynę i wróć do zaufanej kopii.

## Co program sprawdza

[Certyfikator C++](certify_qh_slab_r2.cpp) w trybie `--root` wykonuje dotychczasową pętlę dla jednego z 32 × 64 prostokątów początkowych. Jeden proces obsługuje jeden korzeń jednym wątkiem. Tryb ten nie wystawia globalnego PASS. Nierozstrzygnięta komórka, awaria numeryczna lub błąd środowiska FP uniemożliwia zatwierdzenie korzenia. Zapis liści używa tej samej funkcji C++ co poprzedni tryb. Nie zmieniono progu, podziałów ani wzorów numerycznych.

* `run.json` wiąże przebieg z losowym identyfikatorem, formatem, siatką, progiem, skrótami SHA-256 binarium, wejścia, źródła C++, kontrolera i weryfikatora oraz wybranymi danymi środowiska (system, architektura, libc, Python). Wejście ma także z góry ustalony skrót. Identyfikator przebiegu to skrót dokładnej zawartości manifestu.
* Tylko kontroler z wyłączną blokadą `flock` zapisuje stan. Po poprawnym zakończeniu procesu sprawdza dane liści, liczniki etapów, minimum, kompletność drzewa i dokładne pokrycie korzenia według [reguł R2](verify_topology.py). Przed wznowieniem ponownie sprawdza **każdy** zatwierdzony plik, jego powiązanie z przebiegiem, indeksem i skrót treści. Brakujący plik oznacza pracę do wykonania. Wadliwy plik zatrzymuje obliczenia.
* Każdy zapis powstaje w pliku tymczasowym w tym samym katalogu. Po `fsync` pliku kontroler tworzy docelową nazwę przez `link` bez zastępowania istniejącej nazwy, synchronizuje katalog, usuwa nazwę tymczasową i ponownie synchronizuje katalog. Pozostałości `.part-<32 cyfry hex>` po nagłym przerwaniu są ignorowane. Po błędzie synchronizacji rozstrzyga ponowna walidacja obecnych plików.
* Dopiero po zebraniu 2048 zweryfikowanych korzeni kontroler składa `leaves.tsv` w kolejności indeksów. Ponownie odczytuje pliki, dodaje nagłówek i stopkę R2, sprawdza cały ślad, po czym publikuje go atomowo. Istniejący wynik musi się zgadzać ze złożeniem korzeni. Zachowaj pliki korzeni, manifest i logi. Wykonaj też `python3 verify_topology.py KATALOG/leaves.tsv` i osobną weryfikację liczbową najmniejszych marginesów.

## Krótkie testy i dowody

W klonie z historią Git uruchom `bash run_checkpoint_tests.sh`. [Skrypt](run_checkpoint_tests.sh) pracuje w nowym katalogu tymczasowym, wypisuje jego ścieżkę i zachowuje logi. [Wynik wykonania](checkpoint_logs/driver.log) dotyczy wyłącznie ograniczonej próby.

| Próba | Wynik |
|---|---|
| [Procesy i wznowienie](checkpoint_logs/process.log) | SIGINT, SIGTERM i SIGKILL w czasie pracy nad 1878. Równoległy odczyt działał, drugi zapisujący proces został odrzucony. Po SIGKILL zachowało się 851 liści z 6 korzeni. Przy wznowieniu z innym limitem równoległości doszło 189 liści. Kolejne wznowienie nie uruchomiło obliczeń. Sprawdzono skróty, numery i-węzłów i czasy modyfikacji. |
| [Odniesienie](checkpoint_logs/reference.log) | Korzenie 0, 500, 1600, 1722, 1800, 1862 i 1878. [Kopia wcześniejszego R2](tests/checkpoint_reference.py) z rewizji `d614217` oznacza pozostałe 2041 jako nierozstrzygnięte. Porównanie obejmuje same wiersze liści. Minimum próbki wyniosło 0,22508003099097451. W tej próbie było 851 liści etapu 1 i 189 etapu 2, bez liści etapu 3. |
| [41 kontroli bezpieczeństwa](checkpoint_logs/safety.log) | Sprawdzono m.in. zabicie procesu tuż przed i po utworzeniu nazwy docelowej, symulowany brak miejsca, zmianę binarium, wejścia i weryfikatora, obce pliki, obcięcie, zamianę korzeni, błędne pokrycie nawet po przeliczeniu sumy i uszkodzenie śladu. |
| [Wstrzyknięte usterki](checkpoint_logs/inject.log) | W ograniczonej kopii C++ błędne MXCSR, wyjątek numeryczny i nierozstrzygnięty korzeń nie utworzyły żadnego pliku wyniku. |
| [Scalanie](tests/checkpoint_safety.py) | Dane **syntetyczne** z [generatora](tests/trace_fixture.cpp) obejmowały 2048 indeksów i 2050 wierszy. Sprawdzono zgodność bajtową ze standardowym zapisem R2, odmowę publikacji po błędzie weryfikacji i ponowną finalizację bez zmiany pliku. To wyłącznie test formatu. |
| [Regresja numeryczna](checkpoint_logs/regression_compare.log) | Ponowiono [krótkie testy R2](run_short.sh) i [22 dodatkowe przypadki](run_supplement.sh). 15 plików identycznych bajtowo, w dwóch kolejnych różniły się tylko czasy lub ścieżki tymczasowe. [75 prób przy progu](checkpoint_logs/regression/compare.log) zachowało decyzje. Najmniejszy dodatni zapas w tym zestawie wyniósł około 1,47 × 10⁻¹² w etapie 3. |

Dla 1040 wierszy w każdym z trzech ograniczonych przebiegów (po wznowieniu, bez przerwy i we wcześniejszym R2) uzyskano ten sam skrót SHA-256 `3dc4fe9d1edca8169e0801ae10d298b608bd424dd0cef8936d1b65b31b9b5294`. Wyniki ponowionych testów liczbowych są [w osobnym katalogu](checkpoint_logs/regression). Porównanie ze starszymi logami odtworzysz przez `python3 tests/checkpoint_compare.py checkpoint_logs/regression checkpoint_logs/regression/supplement.log`. Logi kompilacji i uruchomienia są archiwizowane oddzielnie od porównania.

## Granice gwarancji

Potrzebny jest zaufany lokalny system plików z działającymi blokadami, twardymi dowiązaniami i synchronizacją katalogów. Zaplanuj miejsce na pojedyncze zapisy, drugi egzemplarz danych w śladzie końcowym i pliki tymczasowe. Przerwanie procesu i symulacja błędu zapisu nie odtwarzają fizycznej utraty zasilania. Nie testowano NFS, wielu maszyn, migracji środowiska ani pracy na pełnym zbiorze. Skróty wykrywają przypadkowe zmiany. Nie uwierzytelniają autora ani kompilacji i nie chronią przed celowym spreparowaniem całego stanu. Nie podmieniaj plików, narzędzi ani bibliotek w czasie pracy.

Sprawdzenie topologii nie przelicza nierówności fizycznych dla każdego liścia. Etap 3 sprawdzono w odrębnych ograniczonych próbach liczbowych. Odzyskania rzeczywistego korzenia z liśćmi etapu 3 oraz kosztu najdłuższego korzenia nie zmierzono.
