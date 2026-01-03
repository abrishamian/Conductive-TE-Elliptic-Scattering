C              .__________________________________________.
C              |           IN THE NAME OF GOD             |
C              |             M.S.Abrishamian              |
C              |   K.N. Toosi University of Technology    |
C              |               Tehran - Iran              |
C              |             P.O.Box 16315-1355           |
C              |      Email: msabrish@eetd.kntu.ac.ir     |
C              |__________________________________________|
c         ********************************************************
c         *    SCATTERING OF EM WAVE BY A METALIC CYLINDER WITH  *
C         *    DIFFERENT SHAPE                                   *
c         *    METHOD = PO                                       *
c         *    POLARIZATION = TE                                 *
c         *                                                      *
c         ********************************************************
c----->cm4B.for = TE &  METAL & EXTERNAL & NUMERIC(PO)
C***********************************************************************
	PROGRAM MMZCYLIN
	IMPLICIT NONE
	INTEGER MAX
	PARAMETER(MAX = 4000)
	REAL X(MAX),Y(MAX),PHI,DL(MAX),XM,YM,RCS
	REAL AS(2,MAX),AN(2,MAX),PRO,PHI0 
	COMPLEX CJS(MAX),JC,HZ,CONS
	REAL PI,LAMBDA,BETA,FR,A,B,C
	INTEGER ML(2,MAX),NC,I,M,N,NP,I1,I2,NG
C--------------------------<< CONSTANTS >>------------------------------
	JC = (0.D0,1.D0)               !  SQRT(-1)
	PI = DACOS(-1.0D0)             !  PI = 3.1415
	C = 3.E8                       !  SPEED OF LIGHT
	FR = 1.D9                      !  FREQUENCY
	LAMBDA = C/FR                  !  WAVELENGTH
	BETA = 2.D0 * PI / LAMBDA      !  K = WAVE NUMBER
	NG = 15
	PHI0 = PI/2
C---------------------<   MESH GENERATON   >>---------------------------
	N = 3600
	A = LAMBDA
	B = LAMBDA/4
	PRINT*,'A/LAMBDA IN CIRCULAR CYLINDER = ',A/LAMBDA
	CALL HELLIPTIC(A,B,N,X,Y,NP,NC,ML)
	PRINT*,'    NUMBER OF CELLS = ',NC
	PRINT*,'    NUMBER OF NODES = ',NP	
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
c---------------------------<< CURRENT >>-------------------------------
	DO I = 1 , NC
	 I1 = ML(1,I)
	 I2 = ML(2,I)
	 XM = (X(I2)+X(I1))/2
	 YM = (Y(I2)+Y(I1))/2
	 CJS(I) = 2*EXP(JC*BETA*(XM*COS(PHI0)+YM*SIN(PHI0) ) )  
	ENDDO
C-----------------------------------------------------------------------
	OPEN(1,FILE='S3.P')
	DO I = 0 , 360 
	 HZ = (0.0D0,0.D0)
	 PHI = I*PI/180.
	 DO M = 1 , NC
	  I1 = ML(1,M)
	  I2 = ML(2,M)	 
	  XM = ( X(I2) + X(I1) )/2            ! X- CENTER OF CELL M
	  YM = ( Y(I2) + Y(I1) )/2            ! Y- CENTER OF CELL M
	  PRO = AN(1,M)*COS(PHI) + AN(2,M)*SIN(PHI)   ! N*R VECTOR PRODUCT
	  CONS = CEXP(JC*BETA*( XM*COS(PHI) + YM*SIN(PHI) ) )
	  HZ = HZ + DL(M)*CJS(M)*PRO*CONS
	 ENDDO
	 RCS  =  BETA*CABS(HZ)**2/4
	 WRITE(*,41) REAL(I), RCS/LAMBDA
	 WRITE(1,41) REAL(I), RCS/LAMBDA
	ENDDO
 41   FORMAT(3X,F10.4,3X,F10.4)
	STOP
	END
C***********************************************************************
	SUBROUTINE TESTP(X,Y,A,B,ID,K,NP)
	IMPLICIT NONE
	REAL X(*),Y(*),A,B,A1,B1,R
	INTEGER K,NP,ID
	DO K = 1 , NP
	 A1 = ABS(A - X(K))
	 B1 = ABS(B - Y(K))
	 R = SQRT( A1*A1 + B1*B1  )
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
	COMPLEX FUNCTION H(N,X)
	IMPLICIT  NONE
	REAL X,T,Y,SIG,BN,BK,BKP1,BKP2,TINY,JN,J1,J0
	REAL Y0,YN,YK,YKM1,YKM2,C(5),PI,GAMMA
	INTEGER M,MM,IU,N,K
	DATA C/17.1032, 0.2639, 0.6487, -0.0018, 0.6457/
	PI = DACOS(-1.D0)
	IU = ABS(X)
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
	Y = 2.D0/PI*( LOG(X/2.) + GAMMA )*BK - 4.D0/PI*Y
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
	SUBROUTINE HELLIPTIC(A1,B1,N,X,Y,NP,NC,ML)
	IMPLICIT NONE
	REAL PHI,DPH,X(*),Y(*),A,B,PI,A1,B1
	INTEGER NP,NC,ML(2,*),ID,I,N,K
	PI = ACOS(-1.D0)
	DPH = PI/N
	DO I = 1 , N
	 PHI = (I-0.5)*DPH 
	 NC = NC + 1
	 A =  A1*COS(PHI)
	 B =  B1*SIN(PHI)
	 CALL TESTP(X,Y,A,B,ID,K,NP)
	 IF(ID.EQ.0)THEN
	  ML(1,NC) = K
	 ELSE
	  ML(1,NC) = NP
	 ENDIF
	 PHI = (I+0.5)*DPH
	 A = A1*COS(PHI)
	 B = B1*SIN(PHI)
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

