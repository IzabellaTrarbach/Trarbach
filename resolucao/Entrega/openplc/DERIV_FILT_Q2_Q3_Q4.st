(* Corpo do bloco de funcao DERIV_FILT do projeto PI_DtwoGL_prll_uno_beta_Dmin.
   Entradas: RUN (=MF), XIN (=-kd*VP*M_ACAO), TF (=Tf_D), TS=0.02 s.  Saida: XOUT = derivada filtrada. *)
(* Derivada filtrada de 2a ordem: D(s) = s/(TF*s + 1)^2 aplicada em XIN *)
(* XIN ja chega multiplicado por -kd*M_ACAO                               *)
IF RUN THEN
  XF := XF + TS/(TF + TS)*(XIN - XF);
  XOUT := TF/(TF + TS)*XOUT + (XF - XF_ANT)/(TF + TS);
  XF_ANT := XF;
ELSE
  (* em manual acompanha a entrada: transferencia M->A sem pulso *)
  XF := XIN;
  XF_ANT := XIN;
  XOUT := 0.0;
END_IF;
