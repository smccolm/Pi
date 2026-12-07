"""Independent verifier. This program runs only after the timed process has exited."""
import json
from pathlib import Path
import sys

PERF = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(PERF/"campbell"),str(PERF)]
from check_formula import paper_coefficients
from flint import arb, ctx
from ten_verify import decode


def check_certificate(raw, n, digits):
    m,e = decode(raw)
    with ctx.workdps(digits+56):
        difference = arb((m,e)) - arb.pi()
    with ctx.workdps(650):
        a,b,z = paper_coefficients()
        log_c = arb(6*n+1).lgamma()-arb(3*n+1).lgamma()-3*arb(n+1).lgamma()
        term = log_c.exp()*(z/1728)**n*(a+b*n)
        err = term.abs_upper()*2*abs(z)/(1-2*abs(z))
        finite_tail = arb(term.mid(),term.rad()+err)
        p = arb.pi()
        predicted = p*p*finite_tail/(1-p*finite_tail)
        relative_error = abs(difference/predicted-1)
        if not relative_error < arb(10)**-32:
            raise ArithmeticError(("Finite-tail check failed",n,relative_error))
        return dict(relative_error_upper=float(relative_error.abs_upper()),matching_relative_decimal_digits_at_least=32)


if __name__ == "__main__":
    ctx.threads = 32
    path,n,digits = sys.argv[1:]
    print(json.dumps(check_certificate(Path(path).read_bytes(),int(n),int(digits))))
