function p=beam_recover_linear(c,u,gamma)

d=c.Joint.H*(c.T*u)+c.Joint.Hf*gamma;
p=c.KLocal*d-c.FGravityLocal*gamma;
end
