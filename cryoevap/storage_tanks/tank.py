import numpy as np
# from ..cryogens.cryogen import Cryogen
from ..cryogens.cryogen import Cryogen

# Open source Coolprop module
import CoolProp.CoolProp as CP

# Numerical integration of ODE systems
from scipy.integrate import solve_ivp

# Simpson's rule for integration with 2nd order accuracy
from scipy.integrate import simpson

# Linear interpolant to reconstruct solutions
from scipy.interpolate import interp1d

from scipy.optimize import fsolve
from scipy.optimize import root_scalar


# Plotting routines
from . import plots

class Tank:
    """ Class to be used as a container for the
    evaporation of pure cryogens"""

    def __init__(self, d_i, d_o, V, 
                 vapour_geometry = 'cylindrical', liquid_geometry = 'cylindrical', 
                 LF = 0.97, L = None, head_type = "flat"):
        """ Class constructor """
        # Compulsory parameters
        self.d_i = d_i  # [m] Tank internal diameter
        self.d_o = d_o  # [m] Tank external diameter
        self.V   = V  # [m^3] Tank volume
        self.LF  = LF # Initial liquid filling
        self.Geo_v = vapour_geometry
        self.Geo_l = liquid_geometry
        self.head_type = head_type # new attribute

#Nuevos cambios (Fabián)
        if self.Geo_l == "cylindrical":
            if self.head_type != "flat":
                raise NotImplementedError("La geometría vertical actualmente solo está implementada con tapas planas.")

        if self.head_type not in ("flat","hemispherical",None):
            raise ValueError("head_type debe ser 'flat', ""'hemispherical' o None.")

#Fin cambios (Fabián)

        if self.Geo_l == "cylindrical":
            self.A_T = np.pi * d_i ** 2 / 4  # [m^2] cross section area
            self.l   = V / self.A_T  # [m] Tank height

        elif self.Geo_l == "spherical":
            self.l = d_i
            self.z = np.roots([-np.pi/3,np.pi*self.l/2,0,-self.V*self.LF])[1]
            assert(self.z<self.l and self.z>=0 and isinstance(self.z,float))
            self.A_T = abs(np.pi*(2*self.d_i/2 * self.z - self.z**2))

        elif self.Geo_l == 'horizontal':
            self.l   = d_i  # [m] Tank diameter
            self.L   = L    # [m] Tank length
            self.z   = self._z_L()

            #Cambio (Fabián)

            # Mitad del largo de la cuerda líquido-vapor
            half_chord = np.sqrt(np.maximum(self.d_i * self.z- self.z**2,0))

            # Interfase dentro de la sección cilíndrica
            A_T_cylinder = (2.0* self.L* half_chord)

            if self.head_type == "flat":

                self.A_T = A_T_cylinder

            elif self.head_type == "hemispherical":

                # Las dos tapas semiesféricas aportan
                # en conjunto una sección circular
                A_T_heads = (np.pi* half_chord**2)

                self.A_T = (A_T_cylinder+ A_T_heads)

            else:

                raise ValueError("For a horizontal tank, head_type must be 'flat' or 'hemispherical'.")


            #Fin del Cambio 

            #radius   = np.sqrt(self.d_i*self.z - self.z**2)
            #self.A_T = self.L * 2*radius  # [m^2] cross section area. Le saqué las tapas redondas.


        self.cryogen = Cryogen()  # Empty Cryogen, see Cryogen class

        # Simulation control

        # Initialise dimensionless grid with 100 nodes as default
        self.z_grid = np.linspace(0, 1, 100)

        # Solution object
        self.sol = None

        # Time interval in seconds to plot vapour temperature profile
        self.time_interval = 3600

        # Store integrated quantities as dictionaries
        self.data = {'Time':[], 'Tv_avg': [], 'rho_V_avg': [],
                    'Q_VL': [],'Q_L': [], 'Q_V': [],
                    'V_L': [], 'B_L': [], 'BOG': [],
                    'drho_V_avg': [], 'dV_L': []}
        pass

    def calculate_z_height(self, h, V):
        """Auxiliary function to calculate the height of the liquid using root_scalar of scipy.optimize"""
        # Cambios (Fabián)
        
        # Liquid volume inside the cylindrical section
        V_c = self.L * ((self.d_i*0.5)**2 * np.acos(((self.d_i*0.5) - h) / (self.d_i*0.5)) - ((self.d_i*0.5) - h) * np.sqrt(2 * (self.d_i*0.5) * h - h**2))

        if self.head_type == "flat":

            # Flat heads do not add internal volume
            V_calculated = V_c

        elif self.head_type == "hemispherical":

            # The two hemispherical heads together form one sphere
            V_s = (1/3) * np.pi * h**2 * (3 * (self.d_i*0.5) - h)

            V_calculated = V_c + V_s

        else:

            raise ValueError("For a horizontal tank, head_type must be 'flat' or 'hemispherical'.")

        return V_calculated - V
        # Fin de los cambios 
       
    def _horizontal_section(self, z):
        """Geometry of a horizontal tank at height z above the inner bottom.

        Returns the horizontal cross-section A(z), its derivative dA/dz and
        the wall perimeter P(z) = dA_wall/dz, for flat or hemispherical heads.
        With half-chord c = sqrt(2Rz - z^2):
            A    = 2 L c            (+ pi c^2           hemispherical heads)
            dA/dz = 2 L (R - z)/c    (+ 2 pi (R - z)     hemispherical heads)
            P    = 2 L R / c        (+ 4 c flat heads | + 2 pi R hemispherical)
        """
        R = self.d_i / 2.0
        c2 = np.maximum(2.0 * R * z - z**2, 1e-12)
        c = np.sqrt(c2)
        A = 2.0 * self.L * c
        dA_dz = 2.0 * self.L * (R - z) / c
        P = 2.0 * self.L * R / c
        if self.head_type == "flat":
            P = P + 4.0 * c
        elif self.head_type == "hemispherical":
            A = A + np.pi * c2
            dA_dz = dA_dz + 2.0 * np.pi * (R - z)
            P = P + 2.0 * np.pi * R
        else:
            raise ValueError("For a horizontal tank, head_type must be 'flat' or 'hemispherical'.")
        return A, dA_dz, P

    def _z_L(self):
        return root_scalar(self.calculate_z_height, args=(self.LF*self.V), method='brentq', bracket=[1e-6, self.d_i]).root


    def set_HeatTransProps(self, U_L, U_V, T_air, Q_b_fixed=None, Q_roof=0, eta_w = 0):
        """Set separately tank heat transfer properties
        
        Inputs:
            U_L: liquid phase overall heat transfer coefficient / W m^-2 K ^-1
            U_V: vapour phase overall heat transfer coefficient / W m^-2 K ^-1
            T_air: Temperature of the surroundings / K
            Q_b_fixed: Fixed bottom heat ingress if specified 
        
        Returns:
            None
        """
        # Tank parameters
        self.U_L = U_L  
        self.U_V = U_V 
        self.Q_roof = Q_roof  
        self.T_air = T_air 

        # The walls and roof materials are the same, hence, it is assumed
        # that their heat transfer coefficients are the same
        self.U_roof = U_V         

        # By default, the roof is thermally insulated
        self.roof_BC = "Neumann"  

        # In large scale applications, the tank bottom is heated by en
        # electric element at a constant rate to prevent ground freezing. 
        self.Q_b_fixed = Q_b_fixed 

        # Wall heat partitioning fraction
        self.eta_w = eta_w         

        pass

    def evaporate(self, t_f):
        ''' Simulates the isobaric evaporation of the stored cryogen for the time t_f
        '''
        # Convert initial vapour temperature in an array
        self.cryogen.T_V = self.cryogen.T_V * np.ones(len(self.z_grid))

        # Define time span to evaluate the solution
        t_eval = np.arange(0, t_f + 1, self.time_interval)

        # Initial liquid volume
        VL_0 = self.V * self.LF

        # Initial vapour temperature
        Tv_0 = np.ones(len(self.z_grid)) * self.cryogen.T_sat

        # Interfacial temperature
        Tv_0[0] = self.cryogen.T_sat

        # Roof temperature
        dz = self.z_grid[1] - self.z_grid[0]

        # Robin BC initial condition
        Tv_0[-1] = ((2 * self.U_roof * (1-self.eta_w) * dz * self.T_air/self.cryogen.k_V_avg +
                    4 * Tv_0[-2] - Tv_0[-3])/(3 + 2 * self.U_roof * (1-self.eta_w)
                                              * dz * self.cryogen.k_V_avg))

        # Concatenate initial conditions in a single vector
        IC = np.append(VL_0, Tv_0)

        self.vz0 = self.v_z

        # Integrate
        sol = solve_ivp(self.sys_isobaric, (0, t_f), IC, t_eval = t_eval, method='RK45', atol=1e-6, rtol=1e-6) #change to RK45

        # Set tank solution object with the volume and vapour temperature profiles
        # as a function of time
        self.sol = sol

        # Reconstruct integrated quantities
        self._reconstruct()
    
    def sys_liq_volume(self, t, y):
        '''
        ODE for the liquid volume. 
        '''
        # The liquid volume is the dependent variable
        V_L = y #y[0]

        # Updates liquid filling
        self.LF = V_L / self.V

        if self.Geo_l == "spherical":
            self.z = np.roots([-np.pi/3,np.pi*self.l/2,0,-self.V*self.LF])[1]
            assert(self.z<self.d_i and self.z>=0 and isinstance(self.z,float))
            self.A_T = abs(np.pi*(2*self.l/2 * self.z - self.z**2))

        # modificación (Fabián)
        elif self.Geo_l == "horizontal":

            # Actualiza la altura de líquido usando el volumen actual
            self.z = self._z_L()

            # Mitad de la cuerda de la interfase líquido-vapor
            half_chord = np.sqrt(np.maximum(self.d_i * self.z- self.z**2,0))

            # Área interfacial dentro de la sección cilíndrica
            A_T_cylinder = 2* self.L* half_chord

            if self.head_type == "flat":

                self.A_T = A_T_cylinder

            elif self.head_type == "hemispherical":

                # Las dos tapas semiesféricas aportan
                # conjuntamente una sección circular
                A_T_heads = (np.pi* half_chord**2)

                self.A_T = (A_T_cylinder+ A_T_heads)

            else:

                raise ValueError("For a horizontal tank, head_type must be 'flat' or 'hemispherical'.")
            
        # Fin de modificación

        # Computes total heat ingress to the liquid
        Q_L_tot = self.Q_L_in + self.Q_b + self.Q_VL(self.cryogen.T_V) + self.Q_wi

        # Calculates latent heat of vaporisation
        dH_LV = self.cryogen.h_V - self.cryogen.h_L

        # Returns RHS of ODE that governs the liquid volume
        return -1 / self.cryogen.rho_L * (Q_L_tot/dH_LV)

    
    def sys_temperature(self, t, y):
        '''
        Method of lines for the vapour temperature
        '''
        # Define vapour temperature as de dependent variable
        T = y

        # Grid and properties initialization
        if self.Geo_l == "cylindrical":
            L_dry = self.l*(1-self.LF) # Dry height of the tank
        
        elif self.Geo_l == "spherical" or self.Geo_l == "horizontal":
            L_dry = self.l - self.z


        # Update average vapour temperature using Simpson's rule
        if self.Geo_v == "spherical":
            h_grid = self.z_grid*(L_dry)+self.z - (self.z_grid[1]-self.z_grid[0])*L_dry/2
            weight = np.sqrt(abs(2*h_grid*self.l/2 - h_grid**2))
            self.cryogen.Tv_avg = simpson(T*weight, self.z_grid)/simpson(weight,self.z_grid)
        
        elif self.Geo_v == "cylindrical":
            weight = None
            self.cryogen.Tv_avg = simpson(T,self.z_grid)
        
        elif self.Geo_v == "horizontal":

            # Altura física de cada nodo dentro de la fase vapor
            h_grid = self.z_grid * L_dry + self.z

            # Mitad de la cuerda horizontal en cada altura
            half_chord = np.sqrt(np.maximum(self.d_i * h_grid - h_grid**2,0.0))

            # Área horizontal aportada por la sección cilíndrica
            weight_cylinder = 2.0 * self.L * half_chord

            if self.head_type == "flat":

                # Las tapas planas no agregan volumen
                weight = weight_cylinder

            elif self.head_type == "hemispherical":

                # Las dos tapas semiesféricas juntas aportan
                # una sección circular en cada altura
                weight_heads = np.pi * half_chord**2

                weight = weight_cylinder + weight_heads

            else:

                raise ValueError("For a horizontal tank, head_type must be 'flat' or 'hemispherical'.")

            self.cryogen.Tv_avg = (simpson(T * weight, self.z_grid)/ simpson(weight, self.z_grid))

            
        # Update vapour temperature
        self.cryogen.T_V = T
        #print(self.cryogen.rho_V_avg)
        # Update average vapour density, thermal conductivity
        # and specific heat capacity using the Simpson's rule
        self.cryogen.update_rho_V(self.z_grid, T, weight)
        self.cryogen.update_k_V(self.z_grid, T, weight)
        self.cryogen.update_cp_V(self.z_grid, T, weight)
        #print(self.cryogen.rho_V_avg)
        # Advective velocity
        v_z = self.v_z

        # Interface velocity
        v_int = v_z * (self.cryogen.rho_V_avg/self.cryogen.rho_L)

        # Vapour thermal diffusivity
        alpha = self.cryogen.k_V_avg/(self.cryogen.rho_V_avg*self.cryogen.cp_V_avg)

        # Uniform spacing
        dz = (self.z_grid[1] - self.z_grid[0])*L_dry

        # Number of grid points
        n = len(self.z_grid)

        # Initialise temperature change vector
        dT = np.zeros(n)

        # Compute the differences
        dT_dz = (T[1:-1] - T[:-2]) / dz

        # Compute the second derivatives
        d2T_dz2 = (T[:-2] - 2*T[1:-1] + T[2:]) / dz**2

        # Compute the wall heating considering the wall heat partitioning.
        # (1-eta_w) is the fraction of the external vapour heat ingress
        # that is transferred in the vapour

        if self.Geo_v == "cylindrical":
            #S_wall for a cylinder
            S_wall = (4*self.U_V*self.d_o/self.d_i**2) * (self.T_air - T[1:-1]) * (1-self.eta_w)
            # Update dT
            dT[1:-1] = alpha*d2T_dz2 - (v_z-v_int) * dT_dz + (alpha/self.cryogen.k_V_avg) * S_wall


        elif self.Geo_v == "spherical":
            z = self.z_grid[1:-1]*L_dry + self.z
            #S_wall for a sphere
            S_wall = 2*self.U_V*(self.T_air - T[1:-1]) * (1-self.eta_w) / (self.cryogen.rho_V_avg * self.cryogen.cp_V_avg *
                                                                           np.sqrt(abs(2*(self.l/2)*(z) - (z)**2)))

            v_z = self.v_z*((self.z/z)*(2*self.d_i/2 - self.z)/(2*self.d_i/2 - z))
            for i, val in np.ndenumerate(z):
                if val>self.d_i*0.98: #lower % makes program run faster but increases temperature at the top of sphere
                    v_z[i[0]] = v_z[i[0]-1]
            
            r = np.sqrt(abs((z)*2*self.l/2 - (z)**2))
            dr_dz = (self.d_i/2 - z)/np.sqrt(abs(2*(z)*self.d_i/2 - (z)**2))

            #Update dT
            dT[1:-1] = alpha*d2T_dz2 - v_z*dT_dz + 2*dr_dz*alpha*dT_dz/r + S_wall
        

        elif self.Geo_v == "horizontal":
            z = self.z_grid[1:-1]*L_dry + self.z
            # Head-aware vapour cross-section A(z), its derivative and the
            # wall perimeter P(z) = dA_wall/dz (see _horizontal_section)
            A_cs, dAcs_dz, P_wall = self._horizontal_section(z)
            A_int, _, _ = self._horizontal_section(self.z)
            # Wall heating per unit vapour volume: perimeter / cross-section
            S_wall = self.U_V * (self.T_air - T[1:-1]) * (1-self.eta_w) * (P_wall / A_cs)
            # Mass conservation of the rising vapour: v(z) A(z) = v(z_L) A(z_L)
            v_z = self.v_z * (A_int / A_cs)
            # Geometric term from the variable cross-section
            geom_term = alpha * (dAcs_dz / A_cs) * dT_dz
            # Update dT
            dT[1:-1] = alpha*d2T_dz2 + geom_term - (v_z-v_int) * dT_dz + (alpha/self.cryogen.k_V_avg) * S_wall

            dA_dz = -P_wall
            dV_dz = -A_cs
            self.dA_dz = dA_dz
            self.dV_dz = dV_dz
            self.z_local = z  # para graficar luego en función de z

        # DIFFERENTIAL BOUNDARY CONDITIONS
        # In the vapour-liquid interface the
        # temperature is constant for isobaric evaporation
        dT[0] = 0

        # 2nd order extrapolation
        # Assumes that the wall heat flow partitioning also applies at the tank roof
        if self.roof_BC == "Robin":
            dT[-1] = (4*dT[-2] - dT[-3])/(3 + 2 * self.U_roof * (1-self.eta_w) * dz)
        else:
            # Neumann boundary condition
            dT[-1] = (4*dT[-2] - dT[-3])/3
            #dT[-1] = dT[-2]
        
        return dT
    
    def sys_isobaric(self, t, y):
        '''
        Constructs liquid volume + vapour temperature subsystem
        '''
        # Liquid volume derivative
        # dV = self.sys_liq_volume(self, t, y[0])
        dV = self.sys_liq_volume(t, y[0])
        # ODE system with nodal vapour temperature derivatives
        #dT_V =  self.sys_temperature(self, t, y[1:])
        dT_V =  self.sys_temperature(t, y[1:])

        # Return right hand side of the ODE system
        return np.append(dV, dT_V)

    def evap_rate(self):
        '''
        Calculates evaporation rate after completing an evaporation
        '''
        if self.sol is None:
            print("No solution available, perform tank.evaporate() to construct solution")
            return
        else:
            # Calculates latent heat of vaporisation
            dH_LV = self.cryogen.h_V - self.cryogen.h_L

            return 1 /dH_LV * (self.Q_b + self.data['Q_L'] + self.data['Q_VL'] + self.data['Q_Vw'])
        
    def Q_VL(self, T_V):
        '''
        Calculate vapour to liquid heat transfer rate
        using the Fourier's law
        '''

        # Temperature gradient at the interface
        dz = (self.z_grid[1] - self.z_grid[0])*self.l_V
        dTdz_i = (-3 * T_V[0] + 4 * T_V[1] - T_V[2])/(2*dz)
        
        return self.cryogen.k_V_avg * self.A_T * dTdz_i
    
    # Plotting routines
    def plot_tv(self):
        '''
        Plots vapour temperature profile after running a solution
        '''

        if self.sol is None:
            raise TypeError('The solution object tank.sol does not exist.\n'
                            'Run tank.evaporate(t) to generate a solution\n'
                            'and thereafter run tank.plot_tv() again')  

        # Produce vapour temperature plot
        plots.plot_tv(self)
        return
    
    def plot_V_L(self, unit='m3'):
        '''
        Plots liquid volume as a function of time

        Inputs:
            unit: 'm3', 'L', 'mL'
            
        Returns:
            None
        '''

        if self.sol is None:
            raise TypeError('The solution object tank.sol does not exist.\n'
                            'Run tank.evaporate(t) to generate a solution\n'
                            'and thereafter run tank.plot_V_L() again')  

        # Produce liquid volume plot
        plots.plot_V_L(self, unit)

    def plot_BOG(self, unit='kg/h'):
        '''
        Plots boil off gas rate as a function of time

        Inputs:
            unit: 'kg/h', 'kg/s', 'g/s'
        Returns:
            None
        '''

        if self.sol is None:
            raise TypeError('The solution object tank.sol does not exist.\n'
                            'Run tank.evaporate(t) to generate a solution\n'
                            'and thereafter run tank.plot_BOG() again')  

        # Produce liquid volume plot
        plots.plot_BOG(self, unit)

    def plot_Q(self, unit='kW'):
        '''
        Plots vapour to liquid heat transfer rate

        Inputs:
            tank: Tank object with a sol object 
            unit: [Q_V, Q_L, Q_VL], units. kW or W
        
        Returns:
            None:
        '''
        if self.sol is None:
            raise TypeError('The solution object tank.sol does not exist.\n'
                            'Run tank.evaporate(t) to generate a solution\n'
                            'and thereafter run tank.plot_QVL() again') 

        # Produce liquid volume plot
        plots.plot_Q(self, unit)

    def plot_l_L(self):
        if self.sol is None:
            raise TypeError('The solution object tank.sol does not exist.\n'
                            'Run tank.evaporate(t) to generate a solution\n'
                            'and thereafter run tank.plot_lL() again')
        plots.plot_l_L(self)

    def plot_A_T(self):
        if self.sol is None:
            raise TypeError('The solution object tank.sol does not exist.\n'
                            'Run tank.evaporate(t) to generate a solution\n'
                            'and thereafter run tank.plot_AT() again')
        plots.plot_A_T(self)
    
    def plot_LF(self):
        if self.sol is None:
            raise TypeError('The solution object tank.sol does not exist.\n'
                            'Run tank.evaporate(t) to generate a solution\n'
                            'and thereafter run tank.plot_LF() again')
        plots.plot_LF(self)
    
    def plot_rho_V_avg(self):
        if self.sol is None:
            raise TypeError('The solution object tank.sol does not exist.\n'
                            'Run tank.evaporate(t) to generate a solution\n'
                            'and thereafter run tank.plot_rhoVavg() again')
        plots.plot_rho_V_avg(self)

    def plot_vz(self):
        if self.sol is None:
            raise TypeError('The solution object tank.sol does not exist.\n'
                            'Run tank.evaporate(t) to generate a solution\n'
                            'and thereafter run tank.plot_rhoVavg() again')
        plots.plot_vz(self)

    def plot_vz_h(self):
        if self.sol is None:
            raise TypeError('The solution object tank.sol does not exist.\n'
                            'Run tank.evaporate(t) to generate a solution\n'
                            'and thereafter run tank.plot_rhoVavg() again')
        plots.plot_vz_h(self)

    def _reconstruct(self):
        '''
        Reconstructs integrated quantities such as the vapour
        to liquid heat transfer rate (Q_VL), the liquid heat ingress
        (Q_Lin) and the vapour heat ingress (Q_V)
        '''
        Q_VL = []
        Tv_avg = []
        rho_V_avg = []
        A_T_horizontal = [] # Agregado x Fabián para construir el area en cada instante

        # Extract time-steps in seconds
        self.data['Time'] = self.sol.t

        # Reconstruct liquid length for heat transfer calculations
        if self.Geo_l=="cylindrical":
            l_L = self.sol.y[0] / self.A_T

        elif self.Geo_l =="spherical":
            l_L = np.ones_like(self.sol.y[0])
            for i in range(len(self.sol.y[0])):
                l_L[i] = np.roots([-np.pi/3,np.pi*self.l/2,0,-self.sol.y[0][i]])[1]
                assert(l_L[i]<self.l and l_L[i]>=0)

        elif self.Geo_l == "horizontal":
            l_L = np.ones_like(self.sol.y[0])
            for i in range(len(self.sol.y[0])):
                l_L[i] = root_scalar(self.calculate_z_height, args=(self.sol.y[0][i]), method='brentq', bracket=[1e-6, self.d_i]).root


        vz_avg = []
        vz_list=[]

        for i in range(0, len(self.sol.t)):
            # Get the temperature at this time step
            T_v = self.sol.y[1:, i]

            # Calculate and append Q_VL
            
            # Update vapour thermal conductivity
            if self.Geo_v == "spherical":
                #h_grid = self.z_grid*(self.l-l_L[i])+l_L[i]
                h_grid = self.z_grid*(self.l-l_L[i])+l_L[i] - (self.z_grid[1]-self.z_grid[0])*(self.l-l_L[i])/2
                weight = np.sqrt(abs(2*h_grid*self.l/2 - h_grid**2))

            # Modificación Fabián
            elif self.Geo_v == "horizontal":

                # Altura física de cada nodo de vapor
                # para el instante reconstruido
                h_grid = (self.z_grid * (self.l - l_L[i])+ l_L[i])

                # Mitad de la cuerda horizontal en cada altura
                half_chord = np.sqrt(np.maximum(self.d_i * h_grid - h_grid**2,0.0))

                # Área aportada por la sección cilíndrica
                weight_cylinder = 2.0 * self.L * half_chord

                if self.head_type == "flat":

                    weight = weight_cylinder

                elif self.head_type == "hemispherical":

                    # Las dos tapas semiesféricas juntas aportan
                    # una sección circular
                    weight_heads = np.pi * half_chord**2

                    weight = weight_cylinder + weight_heads

                else:

                    raise ValueError("For a horizontal tank, head_type must be 'flat' or 'hemispherical'.")
            # Fin de modificación
            else:
                weight = None

            self.cryogen.update_k_V(self.z_grid, T_v, weight)


            # Calculate vapour temperature gradient from the vapour length
            # at the desired tiemstep
            dz = (self.z_grid[1] - self.z_grid[0])* ((self.l - l_L[i]))
            dTdz_i = (-3 * T_v[0] + 4 * T_v[1] - T_v[2])/(2*dz)

            # Cambio Fabian

            # Área interfacial correspondiente al instante actual
            if self.Geo_l == "horizontal":

                # Actualiza la altura utilizada por las propiedades del tanque
                self.z = l_L[i]

                # Mitad de la cuerda líquido-vapor
                half_chord_i = np.sqrt(np.maximum(self.d_i * l_L[i]- l_L[i]**2,0.0))

                # Aporte de la sección cilíndrica
                A_T_i = (2.0* self.L* half_chord_i)

                if self.head_type == "flat":

                    pass

                elif self.head_type == "hemispherical":

                    # Aporte conjunto de las dos tapas semiesféricas
                    A_T_i += (np.pi* half_chord_i**2)

                else:

                    raise ValueError("For a horizontal tank, head_type must be 'flat' or 'hemispherical'.")

                # Actualiza el atributo existente para que v_z
                # use el área correspondiente a este instante
                self.A_T = A_T_i

                # Guarda el resultado para reconstruir la serie temporal
                A_T_horizontal.append(A_T_i)

            else:

                # Para las otras geometrías se conserva
                # el comportamiento actual
                A_T_i = self.A_T


            # Transferencia de calor vapor-líquido
            Q_VL.append(self.cryogen.k_V_avg* A_T_i* dTdz_i)


            self.z = l_L[i]

            vz_list.append(self.v_z)
            

            # Fin de Cambio

            # Average vapour temperature
            if weight is None:
                Tv_avg.append(simpson(T_v, self.z_grid))
            
            elif self.Geo_v == "horizontal":
                Tv_avg.append(simpson(T_v*weight, self.z_grid)/simpson(weight,self.z_grid))

            else:
                Tv_avg.append(simpson(T_v*weight, self.z_grid)/simpson(weight,self.z_grid))
                zed = self.z_grid*(self.d_i-l_L[i]) + l_L[i]
                self.z = l_L[i]
                vz = self.v_z*(l_L[i]/zed)*(2*self.d_i/2 - l_L[i])/(2*self.d_i/2 - zed) #PReguntar a profesor por esto
                for j, val in np.ndenumerate(zed):
                    if val>self.d_i*0.95:
                        vz[j[0]] = vz[j[0]-1]
                vz_avg.append(simpson(vz*weight, self.z_grid)/simpson(weight,self.z_grid))
            

            self.cryogen.update_rho_V(self.z_grid, T_v, weight)

            # Average vapour density
            rho_V_avg.append(self.cryogen.rho_V_avg)

        # Extrapolate average vapour density for t = 0
        rho_V_avg[0] = self.interpolate(self.sol.t, rho_V_avg)
        rho_V_avg = np.array(rho_V_avg)

        # Vectorise
        self.data["z"] = l_L
        
        if self.Geo_l=='spherical':
            self.data["A_T"] = np.pi*abs(2*l_L*self.l/2 - l_L**2) #sphere only
            self.data['vz_avg'] = np.array(vz_avg)

        # Cambio Fabián
        elif self.Geo_l == "horizontal":

            self.data["A_T"] = np.array(A_T_horizontal)

        #Fin cambio 

        self.data['vz']        = np.array(vz_list)
        self.data['V_L']       = self.sol.y[0]
        self.data["LF"]        = self.sol.y[0]/self.V
        self.data['Tv_avg']    = np.array(Tv_avg)
        self.data['dTV_avg']   = self.dydt(self.sol.t,np.array(Tv_avg))
        self.data['rho_V_avg'] = rho_V_avg
        self.data['Q_VL']      = np.array(Q_VL)

        # Reconstruct liquid and vapour heat ingresses.
        # Note that A_L, A_V are not used from the tank
        # but reconstructed from the liquid volume

        # The driving force of Q_V is the average temperature
        if self.Geo_v == "cylindrical" and self.Geo_l == "cylindrical":
            Q_L = self.U_L * (np.pi * self.d_o * l_L) * (self.T_air - self.cryogen.T_sat)
            Q_V = self.U_V * (np.pi * self.d_o * (self.l - l_L) + np.pi*self.d_o**2 / 4) *( self.T_air - self.data['Tv_avg'])
        
        elif self.Geo_v == "spherical" and self.Geo_l == "spherical":
            Q_L = self.U_L * (np.pi * self.d_o * (l_L + (self.d_o-self.d_i)/2)) * (self.T_air - self.cryogen.T_sat)
            Q_V = self.U_V * (np.pi * self.d_o * (self.l - l_L + (self.d_o - self.d_i)/2)) *( self.T_air - self.data['Tv_avg'])
        
        elif self.Geo_v == "spherical" and self.Geo_l == "cylindrical":
            Q_L = self.U_L * (np.pi * self.d_o * l_L) * (self.T_air - self.cryogen.T_sat)
            Q_V = self.U_V*((np.pi*self.d_o**2)/2 + ((self.d_i/2 - l_L)*np.pi*self.d_o))*(self.T_air - self.data['Tv_avg'])
        
        elif self.Geo_v == "horizontal" and self.Geo_l == "horizontal":

            # Radio exterior del tanque
            R_o = self.d_o / 2.0

            # Espesor radial de la pared
            wall_thickness = (self.d_o - self.d_i) / 2.0

            # Altura de la interfase medida desde
            # el fondo de la geometría exterior
            h_o = l_L + wall_thickness

            h_o = np.clip(h_o,0.0,2.0 * R_o)

            # Medio ángulo del arco mojado
            theta = np.arccos(np.clip((R_o - h_o) / R_o,-1.0,1.0))

            # Pared lateral cilíndrica mojada
            A_lateral_wet = (self.d_o* self.L* theta)

            if self.head_type == "flat":

                sqrt_term = np.sqrt(np.maximum(2.0 * R_o * h_o - h_o**2,0.0))

                # Segmento circular mojado en una tapa
                A_one_head_wet = R_o**2 * theta- (R_o - h_o) * sqrt_term

                # El tanque tiene dos tapas planas
                A_heads_wet = 2.0 * A_one_head_wet

                A_total = np.pi * self.d_o * self.L+ 2.0 * np.pi * R_o**2

            elif self.head_type == "hemispherical":

                # Las dos semiesferas juntas equivalen
                # a una superficie esférica
                A_heads_wet = 2.0 * np.pi * R_o * h_o

                A_total = np.pi * self.d_o * self.L+ 4.0 * np.pi * R_o**2

            else:

                raise ValueError("For a horizontal tank, head_type must be 'flat' or 'hemispherical'.")

            A_wet = A_lateral_wet + A_heads_wet
            A_vapour = A_total - A_wet

            Q_L = self.U_L* A_wet* (self.T_air - self.cryogen.T_sat)

            Q_V = self.U_V* A_vapour* (self.T_air - self.data["Tv_avg"])

       # Store reconstructed heat ingresses in the tank object
        self.data['Q_L'] = np.array(Q_L)
        self.data['Q_V'] = np.array(Q_V)
        self.data['Q_Vw'] = np.array(Q_V) * self.eta_w

        # Evaporation rate in kg/s
        self.data['B_L'] = self.evap_rate()

        # Average vapour density time derivative
        self.data['drho_V_avg'] = self.dydt(self.sol.t, rho_V_avg)

        # Liquid volume time derivative
        self.data['dV_L'] = self.dydt(self.sol.t, self.sol.y[0])

        # BOG rate calculation
        self.data['BOG'] = (self.data['B_L']
            + self.data['rho_V_avg'] * self.data['dV_L']
            - (self.V - self.data['V_L']) * self.data['drho_V_avg'])
        return

    def dydt(self, t, y):
        '''
        Calculate state variable derivative finite
        difference approximation dydt. from
        the numerical solution y evaluated in the
        discretized time domain t 
        
        Inputs:
            y: Dependent variable 
            t: Discretized time domain
        
        Returns:
            dy: State variable derivative
        '''
        dy = np.zeros(len(t))
        # dydt|t=0 = 0
        # Assume equally spaced dt
        dt = t[1] - t[0]
        # Second order central differences
        dy[1:-1] = (y[2:] - y[0:-2])/(2*dt)
        # Second order backward differences
        dy[-1] = (3*y[-1] - 4*y[-2] + y[-3])/(2*dt)
        return dy


    def interpolate(self, t, y, t_int = 0):
        '''
        Interpolate/extrapolate dependent variable 
        in the index 0 for purposes of
        reconstructing solutions

        Inputs:
            t_int: interpolation time / s
        '''
        # Create a linear interpolant
        linear_interp = interp1d(t[1:], y[1:],
                                  kind='linear', fill_value='extrapolate')
        return linear_interp(t_int)



    # Properties

    @property
    def l_V(self):
        """Update liquid filling and vapour length"""
        if self.Geo_l=="cylindrical":
            return self.l * (1 - self.LF)  # [m] sets vapour length
        elif self.Geo_l =="spherical" or self.Geo_l == "horizontal":
            return self.l - self.z

    @property
    def A_L(self):
        """Tank wall area in contact with the liquid"""
        if self.Geo_l == "cylindrical":
            return np.pi * self.d_o * self.l * self.LF
        
        elif self.Geo_l == "spherical":
            return np.pi*self.d_o*(self.z + (self.d_o - self.d_i)/2)
        
        # Cambio (Fabián)
        elif self.Geo_l == "horizontal":

            # Radio exterior del tanque
            R_o = self.d_o / 2

            # Espesor radial de la pared
            wall_thickness = (self.d_o - self.d_i) / 2

            # Altura de la interfase medida desde
            # el fondo de la geometría exterior
            h_o = self.z + wall_thickness

            # Protección frente a errores pequeños de redondeo
            h_o = np.clip(h_o,0.0,2.0 * R_o)

            # Medio ángulo asociado al arco mojado
            theta = np.arccos(np.clip((R_o - h_o) / R_o,-1.0,1.0))

            # Área mojada de la sección cilíndrica
            A_lateral = self.d_o* self.L* theta

            if self.head_type == "flat":

                # Área del segmento circular mojado
                # en una tapa plana
                sqrt_term = np.sqrt(np.maximum(2 * R_o * h_o - h_o**2,0))

                A_one_head = (R_o**2 * theta- (R_o - h_o) * sqrt_term)

                # El tanque posee dos tapas planas
                A_heads = 2.0 * A_one_head

            elif self.head_type == "hemispherical":

                # Las dos tapas semiesféricas juntas
                # equivalen a la superficie de una esfera
                # cortada a la altura h_o
                A_heads = (2.0* np.pi* R_o* h_o)

            else:

                raise ValueError("For a horizontal tank, head_type must be 'flat' or 'hemispherical'.")

            return A_lateral + A_heads
        
        # Fin del cambio 
    @property
    def A_V(self):
        """Tank wall area in contact with the vapour"""
        if self.Geo_l == "cylindrical":
            return np.pi * self.d_o * self.l * (1-self.LF) + np.pi*self.d_o**2 / 4
        
        elif self.Geo_l == "spherical":
            return np.pi*self.d_o * (self.d_o-(self.z + (self.d_o - self.d_i)/2))
       
        #Cambio (Fabián)
        elif self.Geo_l == "horizontal":

            # Radio exterior
            R_o = self.d_o / 2.0

            # Área lateral de la sección cilíndrica completa
            A_cylinder_total = (np.pi* self.d_o* self.L)

            if self.head_type == "flat":

                # Dos tapas circulares planas
                A_heads_total = (2.0* np.pi* R_o**2)

            elif self.head_type == "hemispherical":

                # Las dos semiesferas juntas forman
                # la superficie de una esfera completa
                A_heads_total = 4.0* np.pi* R_o**2

            else:

                raise ValueError("For a horizontal tank, head_type must be 'flat' or 'hemispherical'.")

            A_total = A_cylinder_total+ A_heads_total

            return A_total - self.A_L

        #Fin del cambio


    @property
    def Q_L_in(self):
        """ Liquid heat ingress through the walls
        in W """
        return self.U_L * self.A_L * (self.T_air - self.cryogen.T_sat)

    @property
    def Q_wi(self):
        """ Heat transferred directly to the vapour-liquid interface
        through the tank wall in contact to the vapour / W """
        return self.U_V * self.A_V * self.eta_w * (self.T_air - self.cryogen.Tv_avg)

    @property
    def v_z(self):
        """Update advective velocity with respect to tank liquid filling"""
        # Initial evaporation rate kg/s
        BL_0 = (self.Q_L_in + self.Q_b + self.Q_wi) / ((self.cryogen.h_V - self.cryogen.h_L))
        if self.Geo_v == "cylindrical":
            v_z = 4 * BL_0 / (self.cryogen.rho_V_sat * np.pi * self.d_i ** 2)
        elif self.Geo_v == "spherical" or self.Geo_v == "horizontal":
             v_z = BL_0/(self.cryogen.rho_V_sat*self.A_T)
        return v_z

    @property
    def b_l_dot(self):
        """Returns evaporation rate in kg/s
        """
        return self.v_z * self.A_T * self.cryogen.rho_V_avg


    @property
    def Q_b(self): #needs to be changed for spherical
        if self.Geo_l =="cylindrical":
            if self.Q_b_fixed is None:
                "If Q_b_fixed is not set, calculate"
                return self.U_L * self.A_T * (self.T_air - self.cryogen.T_sat)
            else:
                return self.Q_b_fixed
        elif self.Geo_l == "spherical" or self.Geo_l == "horizontal":
            return 0.0 if self.Q_b_fixed is None else self.Q_b_fixed

    @property
    def tau(self):
        '''Provides a conservative estimate of the 
        duration of the transient period
        of rapid vapour heating'''
        return self.l_V/self.v_z
