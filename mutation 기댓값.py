import math
from decimal import Decimal

def p(jisu):
  return((5/98)**(jisu))

def q(jisu):
  return((93/98)**(jisu))

Ex = 0
for i in range(1, 5001):
  Ex += math.comb(5000,i) * p(i) * q(5000-i)

#error: too large

print(Ex)
