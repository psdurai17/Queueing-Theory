%Arrival1 in hyper-Exponential distribution 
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
    c=0.5;
    He1=(c/m1)+((1-c)/(m1^2));            %Service First Moment
    He2=(c/m2)+((1-c)/(m2^2));            %Complete vacation First Moment
    Hf1=((2*c)/(m1^2))+((2*(1-c))/(m1^4));        %Service Second Moment
    Hf2=((2*c)/(m2^2))+((2*(1-c))/(m2^4));        %Complete vacation Second Moment
    HW=((c*m3)/(m3+the))+(((1-c)*(m3^2))/(the+(m3^2)));      %HWorking vacation LST
    HW1=((c*m3)/((m3+the)^2))+(((1-c)*(m3^2))/((the+(m3^2))^2));  %First derivative of HWV
    HW11=((c*m3)/(m3+lam+the))+(((1-c)*(m3^2))/(the+lam+(m3^2)));
    HA1=((c*a1)/(a1+lam1))+(((1-c)*(a1^2))/(lam1+(a1^2)));       %LST for retrial orbit-1
    HA11=(1-HA1)/(lam1);  
    HA2=((c*a2)/(a2+lam2))+(((1-c)*(a2^2))/(lam2+(a2^2)));       %LST for retrial orbit-2
    HA22=(1-HA2)/(lam2);
    Hr1=(p*HA1)-(q*(1-HA2))-(lam*He1);
    Hnrr=lam*Hr1;
    Hdr1=(lam*((p*HA11)+(q*HA22)))+(p*HA1)-(q*(1-HA2));
    Hdr2=(q*((HA1*HA22)-(HA2*HA11)))+((q+(lam*He1))*HA11)+(He1*HA1);
    Hdrr=((lam+the)*(Hr1))+((lam^2)*(((1-HW)/the)+(HW11*He2))*Hdr1)+((lam*((lam*(1-HW))+the))*Hdr2);
    Q0=Hnrr/Hdrr;
    Hnrr1=the*Hr1;
    P0=Hnrr1/Hdrr;
    HDR2=-((lam^2)*Hf1)-((2*lam*He1)*(1-(p*HA1)+(q*(1-HA2))))-(2*q*(1-HA2));
    HNR1=((lam+the+(((lam^2)/the)*(1-W))+((lam^2)*W11*e2))*r1)+(lam*((p*A11)+(q*A22)*e1)*(((lam^2)*W11*e2)+((lam^2)*(((1-W)/the)))));
    HNR11=(lam*((lam*(1-W))+the))*((q*A11)+(lam*e1*A11)-(q*((A2*A11)-(A1*A22)))+(e1*A1));
    HU1=NR1+NR11;
    HNRR=(2*(lam^2)*(((lam*W1)/the)+((lam*(1-W))/((the)^2))))*((p*A1)-(q*(1-A2))+((lam+the+(lam*the*e1))*((p*A11)+(q*A22)))+(the*((q*A22)+((lam*f1)/2)+e1)));
    HNRR1=(lam*((lam*(1-W))+the))*(((2*q*(1+(lam*e1)))*((A22*A1)+((1-A2)*A11)))+(A11*((2*lam*e1)+((lam^2)*f1))+(lam*f1*A1)));
    HNRR2=((lam+the+(((lam^2)/the)*(1-W))+((lam^2)*W11*e2))*DR2)+(((lam^3)*W11*f2)*((p*A1)-(q*(1-A2))+(lam*((p*A11)+(q*A22)))));
    HNRR3=(2*lam*(-((lam^2)*W1)+(((lam^2)*W11*e2))))*(A11+(q*(((1-A1)*A22)-((1-A2)*A11)))+(q*(1+(lam*e1))*(A22-A11))+((lam*f1)/2)+(e1*(1-A1)));
    HU2=HNRR+HNRR1+HNRR2+HNRR3;
    Lq=Q0*(((HU2*Hnrr)-((lam*HDR2)*HU1))/(2*(Hnrr^2)));
    Wq=Lq/lam;
    fprintf('\n %0.2f %0.4f  %0.4f  %0.4f',lam1,P0,Lq,Wq)
end

