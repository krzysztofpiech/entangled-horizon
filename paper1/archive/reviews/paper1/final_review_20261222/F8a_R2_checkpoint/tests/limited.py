"""Generate a disposable bounded main. Preserve R2 guards and suppress every Fock branch."""
from pathlib import Path
src=Path('certify_qh_slab_r2.cpp').read_text()
def inject(old,new):
    global src
    assert src.count(old)==1
    src=src.replace(old,new)
inject('long long s2n =','l_unres.push_back({b,0}); continue; // stop before Fock\n                long long s2n =')
inject('double lb1 = screen_fvdg','if(idx==0 && b.depth==0 && std::getenv("AUDIT_FAIL")) throw NumericFailure("injected");\n                double lb1 = screen_fvdg')
inject('auto check_worker =', '''if (omp_get_thread_num()==1 && std::getenv("AUDIT_SSE"))
            _mm_setcsr((_mm_getcsr()&~0x6000u)|0x4000u);
        auto check_worker =''')
inject('    try { check_fp_environment(); }\n    catch (const NumericFailure& e)', '''    if (std::getenv("AUDIT_MAIN"))
        _mm_setcsr((_mm_getcsr()&~0x6000u)|0x2000u);
    try { check_fp_environment(); }
    catch (const NumericFailure& e)''')
Path('limited.cpp').write_text(src)
