$if not set cap $set cap 1000
$if not set feedTemp $set feedTemp 90

Set i / e1*e5 /;
Scalars
    F        feed flow kg per s / 5.555555555555556 /
    b0       feed Brix / 10 /
    bp       product Brix / 70 /
    Tf       feed temperature in C / %feedTemp% /
    Ts       fresh steam saturation temperature in C / 102 /
    Tc       final vapor saturation temperature in C / 55 /
    cp       juice heat capacity in kJ per kg K / 3.8 /
    cw       water heat capacity in kJ per kg K / 4.18 /
    At       area per tube in m2
    Ncap     tube budget / %cap% /;

At = pi * 0.038 * 9.5;
abort$(Ncap < 5 or Ncap <> round(Ncap)) 'Tube budget must be an integer >= 5';
abort$(Tf < 30 or Tf > 120) 'Feed temperature must be in [30,120] C';

Positive Variables L(i), V(i), b(i), theta(i), T(i), DT(i), Q(i);
Variable S;
Integer Variable N(i);

Equations mass(i), solids(i), boiling(i), driving(i), heating(i),
          enthalpy(i), capacity(i), budget;

mass(i).. L(i) + V(i) =e= F$(ord(i)=1) + L(i-1);
solids(i).. b(i)*L(i) =e= b0*F;
boiling(i).. T(i) =e= theta(i) + 0.0954*exp(0.0553*b(i));
driving(i).. DT(i) =e= Ts$(ord(i)=1) + theta(i-1) - T(i);
heating(i).. Q(i) =e= (S*(2501-2.386*Ts))$(ord(i)=1)
                         + V(i-1)*(2501-2.386*theta(i-1));
enthalpy(i).. Q(i) =e= V(i)*(2501+(cw-2.386)*theta(i)) + L(i)*cp*T(i)
                  - cp*((F*Tf)$(ord(i)=1) + L(i-1)*T(i-1));
capacity(i).. Q(i) =l= 9.4915 * (0.5*(b0$(ord(i)=1) + b(i-1) + b(i)))**(-0.652)
                       * At * N(i) * DT(i);
budget.. sum(i,N(i)) =l= Ncap;

S.lo = 0;
L.lo(i) = F*b0/bp; L.up(i) = F;
V.up(i) = F*(1-b0/bp);
b.lo(i) = b0; b.up(i) = bp;
b.fx('e5') = bp;
theta.lo(i) = Tc; theta.up(i) = Ts;
theta.fx('e5') = Tc;
T.lo(i) = Tc; T.up(i) = Ts;
DT.lo(i) = 1; DT.up(i) = Ts-Tc;
N.lo(i) = 1; N.up(i) = Ncap;

V.l(i) = F*(1-b0/bp)/card(i);
L.l(i) = F - ord(i)*V.l(i);
b.l(i) = b0*F/L.l(i);
theta.l(i) = Ts - ord(i)*(Ts-Tc)/card(i);
T.l(i) = theta.l(i) + 0.0954*exp(0.0553*b.l(i));
DT.l(i) = (Ts-Tc)/card(i) - (T.l(i)-theta.l(i));
S.l = V.l('e1');
Q.l(i) = V.l(i)*(2501-2.386*Ts);
N.l(i) = floor(Ncap/card(i));

Model evaporator / all /;
option minlp=sbb, nlp=conopt, optcr=0.001, reslim=30, decimals=8;
solve evaporator using minlp minimizing S;

Scalar massError, energyError, capacityExcess, countError;
massError = smax(i, abs(L.l(i)+V.l(i)-F$(ord(i)=1)-L.l(i-1)));
energyError = smax(i, max(heating.infeas(i), enthalpy.infeas(i)));
capacityExcess = smax(i, capacity.infeas(i));
countError = smax(i, abs(N.l(i)-round(N.l(i))));

abort$((evaporator.modelstat <> 1 and evaporator.modelstat <> 2
        and evaporator.modelstat <> 8)
       or max(massError, energyError, capacityExcess, countError,
              smax(i, solids.infeas(i)), smax(i, boiling.infeas(i)),
              smax(i, driving.infeas(i)), budget.infeas) > 1e-4
       or smin(i,DT.l(i)) < 0.9999 or S.l <= 0)
    'No verified feasible design returned', evaporator.modelstat, evaporator.solvestat;

Scalar steamEconomy, tubes;
steamEconomy = sum(i,V.l(i))/S.l;
tubes = sum(i,N.l(i));
display evaporator.modelstat, evaporator.solvestat, S.l, steamEconomy,
        tubes, N.l, V.l, L.l, b.l, theta.l, T.l, DT.l, Q.l,
        massError, energyError, capacityExcess;