C              .__________________________________________.
C              |           IN THE NAME OF GOD             |
C              |             M.S.Abrishamian              |
C              |   K.N. Toosi University of Technology    |
C              |               Tehran - Iran              |
C              |             P.O.Box 16315-1355           |
C              |      Email: msabrish@eetd.kntu.ac.ir     |
C              |__________________________________________|
c         *****************************************************************
c         *    SCATTERING OF EM WAVE BY A METALIC ELLIPTIC CYLINDER WITH  *
c         *    METHOD = MOM                                               *
c         *    POLARIZATION = TE                                          *
c         *                                                               *
c         *****************************************************************
c----->cm4B.for = TE &  METAL & EXTERNAL & NUMERIC(MoM)
C***********************************************************************
	PROGRAM MMZCYLIN
	IMPLICIT NONE
	INTEGER MAX
	PARAMETER(MAX = 2000)
	REAL*8 X(MAX),Y(MAX),A,B,PHI,RMN,DL(MAX),XM,XN,YM,YN,RCS
	REAL*8 AS(2,MAX),AN(2,MAX),PRO,PHI0
	COMPLEX*16 G(MAX,MAX+1),CJS(MAX),JC,HZ,H1,H,CONS
	REAL*8 PI,LAMBDA,BETA,FR,C
	INTEGER ML(2,MAX),NC,I,M,N,NP,I1,I2
C--------------------------<< CONSTANTS >>------------------------------
	JC = (0.D0,1.D0)               !  SQRT(-1)
	PI = DACOS(-1.0D0)             !  PI = 3.1415
	C = 3.E8                       !  SPEED OF LIGHT
	FR = 3.D8                      !  FREQUENCY
	LAMBDA = C/FR                  !  WAVELENGTH
	BETA = 2.D0 * PI / LAMBDA      !  K = WAVE NUMBER
C---------------------<   MESH GENERATON   >>---------------------------
	N = 720 
	A = LAMBDA
	B = LAMBDA/4
	CALL ELLIPTIC(A,B,N,X,Y,NP,NC,ML)
	PRINT*,'    NUMBER OF CELLS = ',NC
	PRINT*,'    NUMBER OF NODES = ',NP	
	PHI0 = PI/2                 ! INCIDENT ANGLE
C-----------------------------------------------------------------------
      DO I = 1 , NC
	 I1 = ML(1,I)
	 I2 = ML(2,I)
	 DL(I)= SQRT( (X(I2)-X(I1))**2 + (Y(I2)-Y(I1))**2 )
	ENDDO 
C-------------------------<< UNIT VECTORS >>----------------------------
      DO N = 1 , NC
	 I1 = ML(1,N)
	 I2 = ML(2,N)
	 AS(1,N) = (X(I2)-X(I1))/DL(N)
	 AS(2,N) = (Y(I2)-Y(I1))/DL(N)
	 AN(1,N) = -AS(2,N) 
	 AN(2,N) = AS(1,N)
	ENDDO
C----------------------<< MATRIX COMPUTATION AND FILLING >>---------
	DO M = 1 , NC
	 I1 = ML(1,M)
	 I2 = ML(2,M)	 
	 XM = ( X(I2) + X(I1) )/2  ! X- CENTER OF CELL M
	 YM = ( Y(I2) + Y(I1) )/2  ! Y- CENTER OF CELL M
	 G(M,NC+1)=CDEXP(JC*BETA*(XM*DCOS(PHI0)+YM*DSIN(PHI0)))
	 DO N = 1 , NC
	  IF(M.NE.N)THEN
	   I1 = ML(1,M)
	   I2 = ML(2,M)	 
	   XM = ( X(I2) + X(I1) )/2  ! X- CENTER OF CELL M
	   YM = ( Y(I2) + Y(I1) )/2  ! Y- CENTER OF CELL M

	   I1 = ML(1,N)
	   I2 = ML(2,N)	 
	   XN = ( X(I2) + X(I1) )/2  ! X- CENTER OF CELL N
	   YN = ( Y(I2) + Y(I1) )/2  ! Y- CENTER OF CELL N

	   RMN = DSQRT((XM-XN)**2+(YM-YN)**2)  ! DISTANCE BETWEEN CELLS 
	   PRO = AN(1,N)*(XM-XN)/RMN + AN(2,N)*(YM-YN)/RMN ! N*R VECTOR PRODUCT
	   RMN = BETA * RMN
	   H1 = H(1,RMN)
	   G(M,N) = -JC*BETA*DL(N)*PRO*H1/4.
	  ELSE
	   G(M,N) = 0.5
	  ENDIF
	 ENDDO
	ENDDO
C-----------------------------------------------------------------------
	PRINT*,'MATRIX COMPUTATION IS IN PROGRESS'
	CALL CHOLESKY(G,MAX,MAX,NC,NC+1,CJS)
	PRINT*,'MATRIX COMPUTATION IS COMPLETED'
C-----------------------------------------------------------------------
	OPEN(1,FILE='S2.P')
	DO I = 0 , 360 , 5
	 HZ = (0.0D0,0.D0)
	 PHI = I*PI/180.
	 DO M = 1 , NC
	  I1 = ML(1,M)
	  I2 = ML(2,M)	 
	  XM = ( X(I2) + X(I1) )/2            ! X- CENTER OF CELL M
	  YM = ( Y(I2) + Y(I1) )/2            ! Y- CENTER OF CELL M
	  PRO = AN(1,M)*COS(PHI) + AN(2,M)*SIN(PHI)   ! N*R VECTOR PRODUCT
	  CONS = CDEXP(JC*BETA*( XM*DCOS(PHI) + YM*DSIN(PHI) ) )
	  HZ = HZ + DL(M)*CJS(M)*PRO*CONS
	 ENDDO
	 RCS  = BETA*CDABS(HZ)**2/4
	 WRITE(*,41) REAL(I), RCS/LAMBDA
	 WRITE(1,41) REAL(I), RCS/LAMBDA
	ENDDO
 41   FORMAT(3X,F10.4,3X,F10.4)
	STOP
	END
C***********************************************************************
	SUBROUTINE TESTP(X,Y,A,B,ID,K,NP)
	IMPLICIT NONE
	REAL*8 X(*),Y(*),A,B,A1,B1,R
	INTEGER K,NP,ID
	DO K = 1 , NP
	 A1 = DABS(A - X(K))
	 B1 = DABS(B - Y(K))
	 R = DSQRT( A1*A1 + B1*B1  )
	 IF(R.LT.1.D-6)THEN
	  ID = 0
	  RETURN
	 ENDIF
	ENDDO
	ID = 1
	NP = NP + 1
	X(NP) = A
	Y(NP) = B
	RETURN
	END
C***********************************************************************
	SUBROUTINE CHOLESKY(A,MAX,MAX1,N,M,X)
	IMPLICIT NONE
	INTEGER MAX,MAX1,M,N,NN
	COMPLEX*16 A(MAX,MAX1),X(MAX),SUM
	INTEGER I,J,II,K
	DO J = 2 , M
	 A(1,J) = A(1,J)/A(1,1)
	ENDDO
	DO I = 2 , N
	 DO II = I , N
	  SUM = (0.D0,0.D0)
	  DO K = 1 , I-1
	   SUM = SUM + A(II,K)*A(K,I)
	  ENDDO
	  A(II,I) = A(II,I) - SUM
	 ENDDO
	 DO J = I+1, M
	  SUM = (0.D0,0.D0)
	  DO K = 1 , I-1
	   SUM = SUM + A(I,K)*A(K,J)
	  ENDDO
	  A(I,J) = (A(I,J) - SUM)/A(I,I)
	 ENDDO
	ENDDO
	X(N) = A(N,M)
	DO NN = 1 , N-1
	 SUM = (0.D0,0.D0)
	 I = N - NN
	 DO J = I+1 , N
	  SUM = SUM + A(I,J)*X(J)
	 ENDDO
	 X(I) = A(I,M) - SUM
	ENDDO
	RETURN
	END
C***********************************************************************
	COMPLEX*16 FUNCTION H(N,X)
	IMPLICIT  NONE
	REAL*8 X,T,Y,SIG,BN,BK,BKP1,BKP2,TINY,JN,J1,J0
	REAL*8 Y0,YN,YK,YKM1,YKM2,C(5),PI,GAMMA
	INTEGER M,MM,IU,N,K
	DATA C/17.1032, 0.2639, 0.6487, -0.0018, 0.6457/
	PI = DACOS(-1.D0)
	IU = DABS(X)
	M = INT( C(1)+C(2)*IU+C(3)*IU+C(4)*IU+C(5)*MAX(N,IU) )
	M = 4*INT(M/4)
	MM = M
	TINY = 3.D-35
	K = MM
	BKP1 = 0.0
	BK = TINY*M
	T = 2.D0*BK
	Y = 2.D0*BK/K
	SIG = 1.D0
	DO K = MM-1,0,-1
	 BKP2 = BKP1
	 BKP1 = BK
	 BK = 2*(K+1)*BKP1/X - BKP2 + TINY*M
	 IF(K.EQ.N) BN = BK
	 IF(K.GT.0.AND.MOD(K,2).EQ.0)THEN
	  T = T + 2*BK
	  SIG = -SIG
	  Y = Y + SIG*2.D0*BK/K
	 ENDIF
	 IF(K.EQ.0)T = T + BK
	ENDDO
	GAMMA = 0.57721566490153286D0
	Y = 2.D0/PI*( DLOG(X/2.) + GAMMA )*BK - 4.D0/PI*Y
	JN = BN/T
	J0 = BK/T
	J1 = BKP1/T
	Y0 = Y/T
	IF(N.GT.0)THEN
	 YKM1 = Y0
	 YK = (J1*Y0 - 2.D0/(PI*X))/J0
	 DO K = 2 , N
	  YKM2 = YKM1
	  YKM1 = YK
	  YK = 2.D0*(K-1)*YKM1/X - YKM2
	 ENDDO
	 YN = YK
	ELSE
	 YN = Y0
	ENDIF
	H = CMPLX(JN ,-YN)
	RETURN
	END
C***********************************************************************
	SUBROUTINE ELLIPTIC(A1,B1,N,X,Y,NP,NC,ML)
	IMPLICIT NONE
	REAL*8 PHI,DPH,X(*),Y(*),A,B,PI,A1,B1
	INTEGER NP,NC,ML(2,*),ID,I,N,K
	PI = DACOS(-1.D0)
	DPH = 2*PI/N
	DO I = 1 , N
	 PHI = (I-0.5)*DPH 
	 NC = NC + 1
	 A =  A1*DCOS(PHI)
	 B =  B1*DSIN(PHI)
	 CALL TESTP(X,Y,A,B,ID,K,NP)
	 IF(ID.EQ.0)THEN
	  ML(1,NC) = K
	 ELSE
	  ML(1,NC) = NP
	 ENDIF
	 PHI = (I+0.5)*DPH
	 A = A1*DCOS(PHI)
	 B = B1*DSIN(PHI)
	 CALL TESTP(X,Y,A,B,ID,K,NP)
	 IF(ID.EQ.0)THEN
	  ML(2,NC) = K
	 ELSE
	  ML(2,NC) = NP
	 ENDIF
	ENDDO
	RETURN
	END
C***********************************************************************
