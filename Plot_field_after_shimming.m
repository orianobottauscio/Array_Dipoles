clear all
close all
aus=load("T:\A4IM\SHIMMING\SIMULAZIONI\shim2e\Run1.mat");
np=length(aus.POINTS.B5);
figure(1)
hold on
plot(aus.POINTS.B5(1:np-1),'b','LineWidth',1.5);
xx=[1,np];
yy1=[aus.POINTS.B5(np),aus.POINTS.B5(np)];
yy2=[aus.FieldValues(np),aus.FieldValues(np)];
plot(xx,yy1,'--b','LineWidth',3);
yyaxis right
plot(aus.FieldValues(1:np-1),'r','LineWidth',1.5);
plot(xx,yy2,'--r','LineWidth',3);
legend('Old','Old(B0)','New','New(B0)','Location','best');
