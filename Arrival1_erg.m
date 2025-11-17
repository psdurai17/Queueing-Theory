%arrival1 in erlang-2 distribution (FM - 2/lambda and SM - 6/(lambda)^2)
fprintf('\n lambda1 P0 \t Lq \t Wq')
for lam1=1:0.5:3
    lam2=0.1;
    lam=lam1+lam2;
    a1=8;
    a2=3;
    m1=20;
    m2=5;
    m3=10;
    the=1;
    p=0.9;
    q=1-p;
    E1=2/m1;                    %Service First Moment
    E2=2/m2;                    %Complete vacation First Moment
    F1=6/(m1^2);                %Service Second Moment
    F2=6/(m2^2);                %Complete vacation Second Moment
    EW=(m3^2)/((m3+the)^2);      %EWorking vacation LST
    EW1=(2*(m3^2))/((m3+the)^3); %First derivative of EWV
    EW11=(m3^2)/((lam+the+m3)^2);
    EA1=(a1^2)/((lam1+a1)^2);              %LST for retrial orbit-1
    EA11=(1-EA1)/(lam1);  
    EA2=(a2^2)/((lam2+a2)^2);              %LST for retrial orbit-2
    EA22=(1-EA2)/(lam2);
    Er1=(p*EA1)-(q*(1-EA2))-(lam*E1);
    Enrr=lam*Er1;
    Edr1=(lam*((p*EA11)+(q*EA22)))+(p*EA1)-(q*(1-EA2));
    Edr2=(q*((EA1*EA22)-(EA2*EA11)))+((q+(lam*E1))*EA11)+(E1*EA1);
    Edrr=((lam+the)*(Er1))+((lam^2)*(((1-EW)/the)+(EW11*E2))*(Edr1))+((lam*((lam*(1-EW))+the))*(Edr2));
    Q0=Enrr/Edrr;
    Enrr1=the*Er1;
    P0=Enrr1/Edrr;
    EDR2=-((lam^2)*F1)-((2*lam*E1)*(1-(p*EA1)+(q*(1-EA2))))-(2*q*(1-EA2));
    ENR1=((lam+the+(((lam^2)/the)*(1-EW))+((lam^2)*EW11*E2))*Er1)+(lam*((p*EA11)+(q*EA22)*E1)*(((lam^2)*EW11*E2)+((lam^2)*(((1-EW)/the)))));
    ENR11=(lam*((lam*(1-EW))+the))*((q*EA11)+(lam*E1*EA11)-(q*((EA2*EA11)-(EA1*EA22)))+(E1*EA1));
    EU1=ENR1+ENR11;
    ENRR=(2*(lam^2)*(((lam*EW1)/the)+((lam*(1-EW))/((the)^2))))*((p*EA1)-(q*(1-EA2))+((lam+the+(lam*the*E1))*((p*EA11)+(q*EA22)))+(the*((q*EA22)+((lam*F1)/2)+E1)));
    ENRR1=(lam*((lam*(1-EW))+the))*(((2*q*(1+(lam*E1)))*((EA22*EA1)+((1-EA2)*EA11)))+(EA11*((2*lam*E1)+((lam^2)*F1))+(lam*F1*EA1)));
    ENRR2=((lam+the+(((lam^2)/the)*(1-EW))+((lam^2)*EW11*E2))*(EDR2))+(((lam^3)*EW11*F2)*((p*EA1)-(q*(1-EA2))+(lam*((p*EA11)+(q*EA22)))));
    ENRR3=(2*lam*(-((lam^2)*EW1)+(((lam^2)*EW11*E2))))*(EA11+(q*(((1-EA1)*EA22)-((1-EA2)*EA11)))+(q*(1+(lam*E1))*(EA22-EA11))+((lam*F1)/2)+(E1*(1-EA1)));
    EU2=ENRR+ENRR1+ENRR2+ENRR3;
    Lq=Q0*(((EU2*Enrr)-((lam*EDR2)*EU1))/(2*(Enrr^2)));
    Wq=Lq/lam;
    fprintf('\n %0.2f  %0.4f  %0.4f  %0.4f',lam1,P0,Lq,Wq) 
end
