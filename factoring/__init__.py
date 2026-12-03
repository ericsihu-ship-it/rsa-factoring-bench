"""제곱 합동 X^2 ≡ Y^2 (mod n) 계열 인수분해 세 방식: 딕슨, 연분수법, 이차 체."""

from .cfrac import cfrac
from .dixon import dixon
from .qs import qs

METHODS = {"dixon": dixon, "cfrac": cfrac, "qs": qs}
