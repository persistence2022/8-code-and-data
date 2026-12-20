function b=beam_add_initial_sine(b,amplitude,omega,phase)




b.Sine=struct('Amplitude',amplitude,'Omega',omega,'Phase',phase);
G=beam_sine_particular(b,[0,1]);
b.DPart=[G(1,1);G(2,1)/b.L;G(1,2);G(2,2)/b.L];
pg=[b.EI/b.L^3*(G(4,1)+b.t*G(2,1));-b.EI/b.L^2*G(3,1);...
 -b.EI/b.L^3*(G(4,2)+b.t*G(2,2));b.EI/b.L^2*G(3,2)];
pinitial=b.P*amplitude*omega/b.L*[cos(phase);0;-cos(phase+omega);0];
b.FImp=b.K*b.DPart-pg-pinitial;
end
