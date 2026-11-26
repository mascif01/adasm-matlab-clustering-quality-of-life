rng(040701)
rowp=randperm(178);
Xp=X(rowp,:);
Xr=Xp(1:60,:);

%% exercise 1
%1)Standardize the data
Jc = eye(60)-(1/60)*ones(60);
Sx = 1/60*Xr'*Jc*Xr; 
dSx = diag((Sx).^0.5); 
D = diag(dSx); 
Z = Jc*Xr*D^-1;
Sz = 1/60*Z'*Z;

%2)Euclidian distance
Diss = pdist(Z); 
Dist = squareform(Diss); 

%% 3)compute the WSPP
[UOttWSPP2, bOttWSPP2, aOttWSPP2, fOttWSPP2, iterOttWSPP2]=WSPP(Dist, 2, 50);
[pfWSPP2,DwWSPP2,DbWSPP2] = psF(Z,UOttWSPP2); %our pf is 18.019481535681315

[UOttWSPP3, bOttWSPP3, aOttWSPP3, fOttWSPP3, iterOttWSPP3]=WSPP(Dist, 3, 50);
[pfWSPP3,DwWSPP3,DbWSPP3] = psF(Z,UOttWSPP3); %now our pf is 14.852779738574450

[UOttWSPP4, bOttWSPP4, aOttWSPP4, fOttWSPP4, iterOttWSPP4]=WSPP(Dist, 4, 50);
[pfWSPP4,DwWSPP4,DbWSPP4] = psF(Z,UOttWSPP4); %now our pf is 13.496020533567467

[UOttWSPP5, bOttWSPP5, aOttWSPP5, fOttWSPP5, iterOttWSPP5]=WSPP(Dist, 5, 50);
[pfWSPP5,DwWSPP5,DbWSPP5] = psF(Z,UOttWSPP5); %now our pf is 10.8558

P2 = bOttWSPP2*(ones(60)*ones(60)'-UOttWSPP2*UOttWSPP2')+aOttWSPP2*(UOttWSPP2*UOttWSPP2'-eye(60));
Z2 = linkage(P2);
figure()
dendrogram(Z2,0,ClusterIndices = cluster(Z2,"maxclust",2))

P3 = bOttWSPP3*(ones(60)*ones(60)'-UOttWSPP3*UOttWSPP3')+aOttWSPP3*(UOttWSPP3*UOttWSPP3'-eye(60));
Z3 = linkage(P3);
figure()
dendrogram(Z3,0,ClusterIndices = cluster(Z3,"maxclust",3))

P4 = bOttWSPP4*(ones(60)*ones(60)'-UOttWSPP4*UOttWSPP4')+aOttWSPP4*(UOttWSPP4*UOttWSPP4'-eye(60));
Z4 = linkage(P4);
figure()
dendrogram(Z4,0,ClusterIndices = cluster(Z4,"maxclust",4))

P5 = bOttWSPP5*(ones(60)*ones(60)'-UOttWSPP5*UOttWSPP5')+aOttWSPP5*(UOttWSPP5*UOttWSPP5'-eye(60));
Z5 = linkage(P5);
figure()
dendrogram(Z5,0,ClusterIndices = cluster(Z5,"maxclust",5))

bOttWSPP2-aOttWSPP2 % 1.7692
bOttWSPP3-aOttWSPP3 % 1.6191
bOttWSPP4-aOttWSPP4 % 1.6792
bOttWSPP5-aOttWSPP5 % 1.7021
%fOttWSPP2 = 0.0697
%fOttWSPP3 = 0.0687
%fOttWSPP4 = 0.0665
%fOttWSPP5 = 0.0658

Verultrametrica(P2)
Verultrametrica(P3)
Verultrametrica(P4)
Verultrametrica(P5)
%they're all ultrametric

%% 4)compute the WSP
[UOttWSP2,DbOttWSP2, DwOttWSP2, fOttWSP2, iterOttWSP2]=WSP(Dist, 2, 50);
[pfWSP2,DwWSP2,DbWSP2] = psF(Z,UOttWSP2);
%pf is 23.4893

[UOttWSP3, DbOttWSP3, DwOttWSP3, fOttWSP3, iterOttWSP3]=WSP(Dist, 3, 50);
[pfWSP3,DwWSP3,DbWSP3] = psF(Z,UOttWSP3);
%pf is 18.5574

[UOttWSP4, DbOttWSP4, DwOttWSP4, fOttWSP4, iterOttWSP4]=WSP(Dist, 4, 50);
[pfWSP4,DwWSP4,DbWSP4] = psF(Z,UOttWSP4);
%pf is 13.4707

[UOttWSP5, DbOttWSP5, DwOttWSP5, fOttWSP5, iterOttWSP5]=WSP(Dist, 5, 50);
[pfWSP5,DwWSP5,DbWSP5] = psF(Z,UOttWSP5);
%pf is 11.3049

[UOttWSP6, DbOttWSP6, DwOttWSP6, fOttWSP6, iterOttWSP6]=WSP(Dist, 6, 50);
[pfWSP6,DwWSP6,DbWSP6] = psF(Z,UOttWSP6);
%pf is 10.8528

[UOttWSP7, DbOttWSP7, DwOttWSP7, fOttWSP7, iterOttWSP7]=WSP(Dist, 7, 50);
[pfWSP7,DwWSP7,DbWSP7] = psF(Z,UOttWSP7);
%pf is 8.1019

[UOttWSP8, DbOttWSP8, DwOttWSP8, fOttWSP8, iterOttWSP8]=WSP(Dist, 8, 50);
[pfWSP8,DwWSP8,DbWSP8] = psF(Z,UOttWSP8);
%pf is 7.8713

Q2WSP = UOttWSP2*DbOttWSP2*UOttWSP2'+UOttWSP2*DwOttWSP2*UOttWSP2'-diag(diag(UOttWSP2*DwOttWSP2*UOttWSP2'));
Z2WSP = linkage(Q2WSP);
figure()
dendrogram(Z2WSP,0,ClusterIndices = cluster(Z2WSP,"maxclust",2))

Q3WSP = UOttWSP3*DbOttWSP3*UOttWSP3'+UOttWSP3*DwOttWSP3*UOttWSP3'-diag(diag(UOttWSP3*DwOttWSP3*UOttWSP3'));
Z3WSP = linkage(Q3WSP);
figure()
dendrogram(Z3WSP,0,ClusterIndices = cluster(Z3WSP,"maxclust",3))

Q4WSP = UOttWSP4*DbOttWSP4*UOttWSP4'+UOttWSP4*DwOttWSP4*UOttWSP4'-diag(diag(UOttWSP4*DwOttWSP4*UOttWSP4'));
Z4WSP = linkage(Q4WSP);
figure()
dendrogram(Z4WSP,0,ClusterIndices = cluster(Z4WSP,"maxclust",4))

Q5WSP = UOttWSP5*DbOttWSP5*UOttWSP5'+UOttWSP5*DwOttWSP5*UOttWSP5'-diag(diag(UOttWSP5*DwOttWSP5*UOttWSP5'));
Z5WSP = linkage(Q5WSP);
figure()
dendrogram(Z5WSP,0,ClusterIndices = cluster(Z5WSP,"maxclust",5))

Q6WSP = UOttWSP6*DbOttWSP6*UOttWSP6'+UOttWSP6*DwOttWSP6*UOttWSP6'-diag(diag(UOttWSP6*DwOttWSP6*UOttWSP6'));
Z6WSP = linkage(Q6WSP);
figure()
dendrogram(Z6WSP,0,ClusterIndices = cluster(Z6WSP,"maxclust",6))

Q7WSP = UOttWSP7*DbOttWSP7*UOttWSP7'+UOttWSP7*DwOttWSP7*UOttWSP7'-diag(diag(UOttWSP7*DwOttWSP7*UOttWSP7'));
Z7WSP = linkage(Q7WSP);
figure()
dendrogram(Z7WSP,0,ClusterIndices = cluster(Z7WSP,"maxclust",7))

Q8WSP = UOttWSP8*DbOttWSP8*UOttWSP8'+UOttWSP8*DwOttWSP8*UOttWSP8'-diag(diag(UOttWSP8*DwOttWSP8*UOttWSP8'));
Z8WSP = linkage(Q8WSP);
figure()
dendrogram(Z8WSP,0,ClusterIndices = cluster(Z8WSP,"maxclust",8));


%% 5)compute PD
[UOttPD3, DbOttPD3, DwOttPD3, fOttPD3, iterOttPD3]=PD(Dist, 3, 50);
[pfPD3,DwPD3,DbPD3] = psF(Z,UOttPD3);
%pf of 20.0354

[UOttPD4, DbOttPD4, DwOttPD4, fOttPD4, iterOttPD4]=PD(Dist, 4, 50);
[pfPD4,DwPD4,DbPD4] = psF(Z,UOttPD4);
%pf of 14.9021

[UOttPD5, DbOttPD5, DwOttPD5, fOttPD5, iterOttPD5]=PD(Dist, 5, 50);
[pfPD5,DwPD5,DbPD5] = psF(Z,UOttPD5);
%pf of 10.1411

[UOttPD6, DbOttPD6, DwOttPD6, fOttPD6, iterOttPD6]=PD(Dist, 6, 50);
[pfPD6,DwPD6,DbPD6] = psF(Z,UOttPD6);
%pf of 9.5958

[UOttPD7, DbOttPD7, DwOttPD7, fOttPD7, iterOttPD7]=PD(Dist, 7, 50);
[pfPD7,DwPD7,DbPD7] = psF(Z,UOttPD7);
%pf of 9.7030

[UOttPD8,DbOttPD8, DwOttPD8, fOttPD8, iterOttPD8]=PD(Dist, 8, 50);
[pfPD8,DwPD8,DbPD8] = psF(Z,UOttPD8);
%pf of 10.2702

Q3PD = UOttPD3*DbOttPD3*UOttPD3'+UOttPD3*DwOttPD3*UOttPD3'-diag(diag(UOttPD3*DwOttPD3*UOttPD3'));
Q4PD = UOttPD4*DbOttPD4*UOttPD4'+UOttPD4*DwOttPD4*UOttPD4'-diag(diag(UOttPD4*DwOttPD4*UOttPD4'));
Q5PD = UOttPD5*DbOttPD5*UOttPD5'+UOttPD5*DwOttPD5*UOttPD5'-diag(diag(UOttPD5*DwOttPD5*UOttPD5'));
Q6PD = UOttPD6*DbOttPD6*UOttPD6'+UOttPD6*DwOttPD6*UOttPD6'-diag(diag(UOttPD6*DwOttPD6*UOttPD6'));
Q7PD = UOttPD7*DbOttPD7*UOttPD7'+UOttPD7*DwOttPD7*UOttPD7'-diag(diag(UOttPD7*DwOttPD7*UOttPD7'));
Q8PD = UOttPD8*DbOttPD8*UOttPD8'+UOttPD8*DwOttPD8*UOttPD8'-diag(diag(UOttPD8*DwOttPD8*UOttPD8'));
Verultrametrica(Q8PD)
Verultrametrica(Q7PD)
Verultrametrica(Q6PD)
Verultrametrica(Q5PD)
Verultrametrica(Q4PD)
Verultrametrica(Q3PD) 
Verultrametrica(DbOttPD3)
Verultrametrica(DbOttPD4)
Verultrametrica(DbOttPD5)
Verultrametrica(DbOttPD6)
Verultrametrica(DbOttPD7)
Verultrametrica(DbOttPD8)
%they are ultrametric

Z3PD = linkage(Q3PD);
figure()
dendrogram(Z3PD,0)

Z4PD = linkage(Q4PD);
figure()
dendrogram(Z4PD,0)

Z5PD = linkage(Q5PD);
figure();
dendrogram(Z5PD,0)

Z6PD = linkage(Q6PD);
figure();
dendrogram(Z6PD,0)

Z7PD = linkage(Q7PD);
figure();
dendrogram(Z7PD,0)

Z8PD = linkage(Q8PD);
figure();
dendrogram(Z8PD,0)

%% exercise 2
%since we've already standardised the data, we can move directly to the pca
%1)compute the PCA and determine the optimal number of principal components
figure();
heatmap(Sz);

%equivalently [A,L] = eig (corr(Xr));
[A,L] = eig(Sz); 
diag(L);
%Kaiser criteria
%the first component 4.1607, the second component 1.5063 and the third
%component 1.1904

A3 = A(:,1:3); 
A3r = rotatefactors(A3);
trace(L(1:3,1:3))/trace(L)

%% 2)Compute K-means on the number of component identified in the step 1 (so basically we're asking to do a tandem analysis)
Yp = Z*A3r; 
[loopOttPCA2p, UOttPCA2p, fOttPCA2p, iterOttPCA2p] = kmeansVICHI (Yp,2,100); %loopOtt = 1, fOtt =239.773
[loopOttPCA3p, UOttPCA3p, fOttPCA3p, iterOttPCA3p] = kmeansVICHI (Yp,3,100); %loopOtt = 50, fOtt = 184.867

%% 3)Identify the best K with pF
[vc2, Ym2] = kmeans (Yp, 2,'Replicates', 100); 
[vc3, Ym3] = kmeans (Yp, 3,'Replicates', 100);

[pfPCA2p, DwPCA2p, DbPCA2p] = psF(Yp, UOttPCA2p); %pseudoF of 41.5262
[pfPCA3p, DwPCA3p, DbPCA3p] = psF(Yp, UOttPCA3p); %pseudoF of 34.9301

figure()
silhouette(Yp,vc2); 
figure()
silhouette(Yp,vc3); 

mean(silhouette(Yp,vc2)); %0.5277
mean(silhouette(Yp,vc3)); %0.4507

%% 4)Compute Reduced K-mean
[Urkm2, Arkm2, Yrkm2, frkm2, inrkm2]=REDKM(Z, 2, 3, 50); 
pfrkm2 = psF(Yrkm2, Urkm2); %pseudoF 84.0818

[Urkm3, Arkm3, Yrkm3, frkm3, inrkm3]=REDKM(Z, 3, 3, 50); 
pfrkm3 = psF(Yrkm3, Urkm3); %pseudoF 69.1848

%% 5)Compute Factorial K-means
[Ufkm2, Afkm2, Yfkm2, ffkm2, infkm2]=FKM(Z, 2, 3, 50);
[Ufkm3, Afkm3, Yfkm3, ffkm3, infkm3]=FKM(Z, 3, 3, 50);

pffkm2 = psF(Yfkm2, Ufkm2); %pseudoF of 86.8173
pffkm3 = psF(Yfkm3, Ufkm3); %pseudoF of 70.7685

%% 6)Compute Clustering and Disjoint PCA
[Vcdpca2, Ucdpca2, Acdpca2, Ycdpca2, fcdpca2, incdpca2]=CDPCA(Z, 2, 3, 50);
[Vcdpca3, Ucdpca3, Acdpca3, Ycdpca3, fcdpca3, incdpca3]=CDPCA(Z, 3, 3, 50);

pfcdpca2 = psF(Ycdpca2, Ucdpca2); %pseudoF of 93.9178
pfcdpca3 = psF(Ycdpca3, Ucdpca3); %pseudoF of 51.9750

%% 7)Compute the Double K-means
[Vdkm2, Udkm2, Ymdkm2, fdkm2, indkm2]=DKM(Z, 2, 3, 50);
[Vdkm3, Udkm3, Ymdkm3, fdkm3, indkm3]=DKM(Z, 3, 3, 50);

pfdkm2 = psF(Ymdkm2,Udkm2);
%the pseudoF doesn't seem to be working
pfdkm3 = psF(Ymdkm3,Udkm3);

%% 8)Compare the results by using the confusion matrix (contingency table) between 4 and 5, 6, and 7

%comparison between cDPCA and RKM
Ucdpca2' * Urkm2
Ucdpca3' * Urkm3
%ans = 35     0
%       1    24

%ans = 26     0     0
%       2    18     2
%       0     0    12


%then we can compare cDPCA and FKM
Ucdpca2' * Ufkm2
Ucdpca3' * Ufkm3
%ans = 35     0
%       0    25

%ans = 26     0     0
%       2    19     1
%       0     0    12


%comparing RKM and FKM
Urkm2' * Ufkm2
Urkm3' * Ufkm3
%ans = 35     1
%       0    24

%ans = 28     0     0
%       0    18     0
%       0     1    13


%comparing cDPCA and DKM
Ucdpca2'*Udkm2
Ucdpca3'*Udkm3
%ans = 34     1
%       0    25

%ans = 25     1     0
%       0    22     0
%       0     0    12


%comparing RKM and DKM
Urkm2'*Udkm2
Urkm3'*Udkm3
%ans = 34     2
%       0    24

%ans = 25     3     0
%       0    18     0
%       0     2    12


%comparing FKM and DKM
Ufkm2'*Udkm2
Ufkm3'*Udkm3
%ans = 34     1
%       0    25

%ans = 25     3     0
%       0    19     0
%       0     1    12


%% 9)Compute the explained variance of the different methods from 4 (the k-means) to 7
KM2 = sum(var(Ym2))/trace(L) %0.6540

RKM2 = sum(var(Yrkm2))/trace(L) %0.5503

FKM2 = sum(var(Yfkm2))/trace(L) %0.5432

CDPCA2 = sum(var(Ycdpca2))/trace(L) %0.5254

DKM2 = sum(var(Ymdkm2))/trace(L) %0.1744





