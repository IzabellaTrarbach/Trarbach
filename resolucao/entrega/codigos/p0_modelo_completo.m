% p0_modelo_completo.m - FUNCOES DE TRANSFERENCIA COMPLETAS DE Vc1/Vin, Vc2/Vin E Vc3/Vin (resultado da 1a avaliacao).
% Mostra as contas por extenso e confere o resultado pela matriz de estados (planta_rc.m).
clear; clc;
R = [22000 46800 32600 66800];  C = [947e-6 947e-6 955e-6];       % valores medidos (ohm, farad)
% coeficientes dos nos (cada no: tau*s*V + V = alfa*V_anterior + beta*V_seguinte)
a1 = R(2)/(R(1)+R(2));  b1 = R(1)/(R(1)+R(2));  t1 = R(1)*R(2)/(R(1)+R(2))*C(1);
a2 = R(3)/(R(2)+R(3));  b2 = R(2)/(R(2)+R(3));  t2 = R(2)*R(3)/(R(2)+R(3))*C(2);
a3 = R(4)/(R(3)+R(4));                           t3 = R(3)*R(4)/(R(3)+R(4))*C(3);
printf('alfa1 %.5f  beta1 %.5f  tau1 %.4f s\n', a1, b1, t1);
printf('alfa2 %.5f  beta2 %.5f  tau2 %.4f s\n', a2, b2, t2);
printf('alfa3 %.5f              tau3 %.4f s\n', a3, t3);
% denominador P(s) = p3 s^3 + p2 s^2 + p1 s + p0
p3 = t1*t2*t3;
p2 = t1*(t2+t3) + t2*t3;
p1 = t1*(1-a3*b2) + (t2+t3) - a2*b1*t3;
p0 = 1 - a3*b2 - a2*b1;
printf('\nP(s): p3 = %.2f  p2 = %.3f  p1 = %.4f  p0 = %.5f\n', p3, p2, p1, p0);
D = [p3 p2 p1 p0] / p0;                                           % normalizado (termo constante = 1)
printf('D(s) = %.2f s^3 + %.2f s^2 + %.4f s + 1\n', D(1), D(2), D(3));
% ganhos estaticos e numeradores
K3 = a1*a2*a3/p0;   K2 = a1*a2/p0;   K1 = a1*(1-a3*b2)/p0;
N1 = K1 * [t2*t3/(1-a3*b2), (t2+t3)/(1-a3*b2), 1];                % Vc1: numerador de 2a ordem
N2 = K2 * [t3 1];                                                 % Vc2: zero em -1/tau3
N3 = K3;                                                          % Vc3: sem zeros
printf('\nVc3/Vin = %.5f / D(s)\n', K3);
printf('Vc2/Vin = %.5f (%.4f s + 1) / D(s)\n', K2, t3);
printf('Vc1/Vin = %.5f (%.3f s^2 + %.4f s + 1) / D(s)\n', K1, N1(1)/K1, N1(2)/K1);
% polos e zeros -> constantes de tempo
polos = roots(D);  tau_p = sort(-1 ./ polos, 'descend');
printf('\nPolos: %s  ->  constantes de tempo %.3f, %.3f, %.3f s\n', mat2str(sort(polos)', 4), tau_p);
zeros1 = roots(N1);  printf('Zeros de Vc1: %s -> %.3f e %.3f s\n', mat2str(zeros1', 4), -1/zeros1(1), -1/zeros1(2));
% conferencia: ganho estatico por divisor resistivo
Rt = sum(R);
printf('\nGanhos pelo divisor resistivo: K1 = %.5f  K2 = %.5f  K3 = %.5f\n', sum(R(2:4))/Rt, sum(R(3:4))/Rt, R(4)/Rt);
% conferencia pelas matrizes de estado: G(0) = -C A^-1 B
[A, B] = planta_rc(0);  G0 = -A \ B;
printf('Pela matriz de estados: K1 = %.5f  K2 = %.5f  K3 = %.5f\n', G0);
printf('Autovalores de A: %s (iguais aos polos)\n', mat2str(sort(eig(A))', 4));
