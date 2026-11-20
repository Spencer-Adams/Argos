import json
import numpy as np
import time as time 
from tabulate import tabulate
np.set_printoptions(precision=15)

class Relaxation:
    """This class contains functions that calculates position of nodes, control points, li, xi, eta, phi, psi, P_matrix, A_matrix, gamma_vector, cartesian_velocity, C_p, C_L, C_mle, C_mc/4"""
    def __init__(self, json_file):
        self.json_file = json_file
        self.load_json()

    def load_json(self):
        """This function pulls in all the input values from the json"""
        with open(self.json_file, 'r') as json_handle:
            input_vals = json.load(json_handle)
            self.airfoils = input_vals['airfoils']
            self.alpha_deg = input_vals["alpha[deg]"]
            self.alpha_rad = np.radians(self.alpha_deg)
            self.V_inf = input_vals["freestream_velocity"]
            self.V_inf_vec = np.array([self.V_inf*np.cos(self.alpha_rad), self.V_inf*np.sin(self.alpha_rad)], dtype=float)
            self.initial_vortex = input_vals["initial_vortex"]
            self.acceptable_vort_error = input_vals["acceptable_vort_error"]
            self.acceptable_source_error = input_vals["acceptable_source_error"]
            self.acceptable_Kutta_error = input_vals["acceptable_Kutta_error"]
            self.max_relaxation_iterations = input_vals["max_relaxation_iterations"]
            self.vortex_relaxation_factor = input_vals["vortex_relaxation_factor"]
            self.source_relaxation_factor = input_vals["source_relaxation_factor"]

    def pull_nodes(self, i):
            """Grabs text files with headers and handles both comma and space separators cleanly"""
            foil = self.airfoils[i]
            points = []
            with open(foil, 'r') as text_handle:
                for line in text_handle:
                    line_str = line.strip()
                    # Skip empty lines or the header row
                    if not line_str or 'x' in line_str.lower():
                        continue
                    # Replace commas with spaces to normalize the string
                    normalized_line = line_str.replace(',', ' ')
                    # Split by whitespace (handles spaces, tabs, and multiple spaces)
                    try:
                        coords = list(map(float, normalized_line.split()))
                        points.append(coords)
                    except ValueError:
                        # Safeguard for any other non-numeric lines
                        continue
            self.nodes = np.array(points)
            self.N = len(self.nodes)
            self.M = self.N - 1 # number of control points
            self.control_points = np.zeros((self.M, 2))
            for j in range(self.M):
                self.control_points[j] = 0.5 * (self.nodes[j] + self.nodes[j+1])
            x, y = self.nodes[:, 0], self.nodes[:, 1]
            diff_x = np.diff(x)
            diff_y = np.diff(y)
            self.L_vals = np.sqrt(diff_x**2 + diff_y**2)

    def Argos_init(self):
        """Compute unit tangent and unit normal vectors, Delta s, and initialize sigma and omega per panel"""
        # Vectorized panel delta calculation: difference between adjacent nodes
        # panel_vectors: 2D array of shape (M, 2), containing [dx, dy] for each panel
        panel_vectors = self.nodes[1:] - self.nodes[:-1]
        # self.Delta_s_vector: 1D array of shape (M,1), containing scalar panel lengths
        self.Delta_s_vector = np.linalg.norm(panel_vectors, axis=1)
        # self.unit_tangent_matrix: 2D array of shape (M, 2), containing normalized [tx, ty]
        self.unit_tangent_matrix = panel_vectors / self.Delta_s_vector[:, np.newaxis]
        # self.unit_normal_matrix: 2D array of shape (M, 2), containing normalized [-ty, tx]
        self.unit_normal_matrix = np.stack([-self.unit_tangent_matrix[:, 1], self.unit_tangent_matrix[:, 0]], axis=1)
        # Initialize strengths using vectorized operations
        # self.source_vector: 1D array of shape (M,1), containing initial scalar source strengths
        self.source_vector = -np.sum(self.unit_normal_matrix * self.V_inf_vec, axis=1)
        # self.vortex_vector: 1D array of shape (M,1), containing initial scalar vortex strengths
        self.vortex_vector = np.full(self.M, self.initial_vortex)
        # Separate dx and dy vectors for global coordinate rotations
        # self.dx_vector and self.dy_vector: 1D arrays of shape (M,1)
        self.dx_vector = panel_vectors[:, 0]
        self.dy_vector = panel_vectors[:, 1]
        # Pre-compute the higher-order geometric kernel matrices
        self.calc_xi_eta_phi_psi_matrices()

    def calc_xi_eta_phi_psi_matrices(self):
        """Pre-computes the analytic panel integral kernel matrices using 2D broadcasting"""
        x_n, y_n = self.nodes[:, 0], self.nodes[:, 1]
        # Pull panel vertex arrays to eliminate loops
        xj, yj = x_n[:-1], y_n[:-1]       # Shape (M,), starting node coordinates
        xj1, yj1 = x_n[1:], y_n[1:]       # Shape (M,), ending node coordinates
        # Reshape control points to (M, 1) and panel nodes to (1, M) to create an (M, M) network grid
        ctrl_x = self.control_points[:, 0][:, np.newaxis] # Shape (M, 1)
        ctrl_y = self.control_points[:, 1][:, np.newaxis] # Shape (M, 1)
        # Broadcast local tracking variables across the (M, M) matrix grid
        # dx_mat, dy_mat, l_mat: 2D arrays of shape (M, M) mapping panel properties
        dx_mat = xj1 - xj
        dy_mat = yj1 - yj
        l_mat = self.L_vals
        # xi_mat and eta_mat: 2D arrays of shape (M, M) tracking local panel transformation coordinates
        xi_matrix = (1.0 / l_mat) * (dx_mat * (ctrl_x - xj) + dy_mat * (ctrl_y - yj))
        eta_matrix = (1.0 / l_mat) * (-dy_mat * (ctrl_x - xj) + dx_mat * (ctrl_y - yj))
        # Evaluate analytic integrations seamlessly across the entire (M, M) grid space
        # self.phi_matrix and self.psi_matrix: 2D arrays of shape (M, M) tracking structural flow induction
        self.phi_matrix = np.arctan2(eta_matrix * l_mat, eta_matrix**2 + xi_matrix**2 - xi_matrix * l_mat)
        self.psi_matrix = 0.5 * np.log((xi_matrix**2 + eta_matrix**2) / ((xi_matrix - l_mat)**2 + eta_matrix**2))
        # Handle the numerical self-influence identity boundary manually
        np.fill_diagonal(self.phi_matrix, 0.0)
        np.fill_diagonal(self.psi_matrix, 0.0)

    def calc_v_matrix(self):
        """Calculates total baseline velocity at each control point using vectorized panel matrix operations"""
        # Step 1: Reset baseline velocity matrix to the global freestream vector
        # self.V_matrix: 2D array of shape (M, 2)
        self.V_matrix = np.tile(self.V_inf_vec, (self.M, 1))
        
        # Step 2: Reshape singular strength vectors to (1, M) to multiply column-wise across the (M, M) kernel
        sigma = self.source_vector[np.newaxis, :]  # Shape (1, M)
        omega = self.vortex_vector[np.newaxis, :]  # Shape (1, M)
        
        # Step 3: Compute local induced velocity fields across the entire grid system simultaneously
        # All local arrays below are 2D arrays of shape (M, M)
        u_source_local = (sigma * self.psi_matrix) / (2.0 * np.pi)
        v_source_local = (sigma * self.phi_matrix) / (2.0 * np.pi)
        u_vortex_local = (omega * self.phi_matrix) / (2.0 * np.pi)
        v_vortex_local = -(omega * self.psi_matrix) / (2.0 * np.pi)
        u_local_total = u_source_local + u_vortex_local
        v_local_total = v_source_local + v_vortex_local
        
        # Step 4: Rotate and project local panels back to global Cartesian coordinates using matrix multiplications
        # Sum across axis=1 (columns) to consolidate total induction felt at control point 'i'
        V_x_induced = np.sum((self.dx_vector * u_local_total - self.dy_vector * v_local_total) / self.L_vals, axis=1)
        V_y_induced = np.sum((self.dy_vector * u_local_total + self.dx_vector * v_local_total) / self.L_vals, axis=1)
        
        # Step 5: Append integrated induction contributions back into the master velocity tracker
        self.V_matrix[:, 0] += V_x_induced
        self.V_matrix[:, 1] += V_y_induced
        return self.V_matrix

    def Argos_saver_scheme(self):
        """Executes Hunt's SAVER dual relaxation algorithm with external face jump corrections"""
        ell = 0 
        max_vortical_norm = 100 
        max_source_norm = 100 
        # self.Res_vortex_vector: array of shape (M,1); contains scalar vortex residual associated with each control point
        self.Res_vortex_vector = np.zeros(self.M)
        # self.Res_source_vector: array of shape (M,1); contains scalar source residual associated with each control point
        self.Res_source_vector = np.zeros(self.M)
        # self.V_matrix: array of shape (M, 2); each row is a 2D spatial velocity vector [Vx, Vy]
        self.V_matrix = np.zeros((self.M, 2)) 
        # u_hat: array of shape (M, 2); each row is a 2D unit normal vector [nx, ny]
        u_hat = self.unit_normal_matrix  
        # s_hat: array of shape (M, 2); where each row is a 2D unit tangent vector [tx, ty]
        s_hat = self.unit_tangent_matrix  
        while ((max_vortical_norm > self.acceptable_vort_error) or (max_source_norm > self.acceptable_source_error)) and (ell < self.max_relaxation_iterations):
            ## Calculate baseline integrated induction field
            self.calc_v_matrix()
            
            ## Step 1: Evaluate total velocity components on the EXTERNAL face via row-by-row dot products
            ## Vn_ext: 1D array of shape (M,1), where each element is a scalar normal velocity
            Vn_ext = np.sum(self.V_matrix * u_hat, axis=1) + 0.5 * self.source_vector
            ## Vs_ext: 1D array of shape (M,1), where each element is a scalar tangential velocity
            Vs_ext = np.sum(self.V_matrix * s_hat, axis=1) + 0.5 * self.vortex_vector
            # Vn_ext = self.source_vector 
            # Vs_ext = self.vortex_vector 
            
            ## Step 2: Compute Hunt's normal boundary velocity error (Target - Computed) 
            # epsilon_n: 1D array of shape (M,1), where each element is a scalar normal error
            epsilon_n = 0.0 - Vn_ext ## zero is there as a reminder that the V_nBC is zero. 
            
            ## Step 3: Calculate Hunt's relaxation targets
            ## self.V_inf_vec is a 2D vector containing global [Vx_inf, Vy_inf]
            ## sigma_target: 1D array of shape (M,1), where each element is a scalar source strength
            sigma_target = -np.sum(u_hat * self.V_inf_vec, axis=1) + epsilon_n # axis 1 means that numpy will take the columns of the vector multiplication, and add them together (dot product). Each component of sigma_target thus becomes 1D. 
            # omega_target: 1D array of shape (M,), where each element is a scalar vortex strength target
            omega_target = Vs_ext - np.sum(s_hat * self.V_inf_vec, axis=1)
            
            ## Step 4: Residuals... current value minus Hunt's target destination
            # Both vectors below result in a 1D vector of shape (M,1) containing scalar values
            self.Res_source_vector = self.source_vector - sigma_target
            self.Res_vortex_vector = self.vortex_vector - omega_target
            
            ## Step 5. Relax
            ## self.vortex_vector and self.source_vector are 1D arrays of shape (M,1)
            ## Every component of the source and vortex vectors are adjusted by each associated component in the respective residual vector. 
            self.vortex_vector -= (self.vortex_relaxation_factor * self.Res_vortex_vector)
            self.source_vector -= (self.source_relaxation_factor * self.Res_source_vector)
            
            ## Step 6. Global Kutta condition trailing edge correction at lower (0) and upper (M-1) panels
            # te_error: a raw Python float (scalar)
            te_error = self.vortex_vector[self.M - 1] + self.vortex_vector[0]
            if abs(te_error) > self.acceptable_Kutta_error:
                # Modifies every scalar element in the 1D vortex vector array by subtracting the same global scalar shift
                self.vortex_vector -= 0.5 * self.vortex_relaxation_factor * te_error
                
            ## Check maximum error bounds
            # max_vortical_norm and max_source_norm: raw Python floats (scalars representing the single maximum absolute value in the arrays)
            max_vortical_norm = np.linalg.norm(self.Res_vortex_vector, ord=np.inf)
            max_source_norm = np.linalg.norm(self.Res_source_vector, ord=np.inf)
            
            if ell % 50 == 0:
                print(f"Iteration {ell:3d} -> Max Vortex Res: {max_vortical_norm:.5e} | Max Source Res: {max_source_norm:.5e} | Trailing edge error: {te_error:.5e}")
            ell += 1
            # self.vortex_relaxation_factor *= 0.99995 ## slowly get rid of relaxation
            # self.source_relaxation_factor *= 0.99995
        print("Total iterations = ", ell, " out of ", self.max_relaxation_iterations)

    def compute_pressure_coefficients(self):
        """Calculates the Pressure Coefficient (Cp) vector using vectorized array mapping"""
        V_inf_magnitude = np.linalg.norm(self.V_inf_vec)
        
        # Vs_ext: 1D array of shape (M,), evaluating surface tangent totals simultaneously
        Vs_ext = np.sum(self.V_matrix * self.unit_tangent_matrix, axis=1) + 0.5 * self.vortex_vector
        
        # cp_array: 1D array of shape (M,), containing scalar Cp values
        cp_array = 1.0 - (Vs_ext / V_inf_magnitude) ** 2
        return cp_array
    
    def compute_lift_coefficient(self, cp_array, chord=1.0):
        """Integrates surface pressure distribution to calculate the total Lift Coefficient (CL)"""
        # force_magnitude: 1D array of shape (M,)
        force_magnitude = -cp_array * self.L_vals
        
        # Vectorized summation over global components
        total_force_x = np.sum(force_magnitude * self.unit_normal_matrix[:, 0])
        total_force_y = np.sum(force_magnitude * self.unit_normal_matrix[:, 1])
        
        # Project components into global lift orientation
        lift = total_force_y * np.cos(self.alpha_rad) - total_force_x * np.sin(self.alpha_rad)
        return lift / chord
        
    def program(self, i):
        """This is a run function that uses all of the functions above."""
        self.pull_nodes(i)
        self.Argos_init()
        self.Argos_saver_scheme()
        cp_distribution = self.compute_pressure_coefficients()
        lift_coefficient = self.compute_lift_coefficient(cp_distribution, chord=1.0)
        print("CL: ", lift_coefficient, " for num points = ", self.M)

if __name__ == "__main__":
    time_0 = time.time()
    NACA_object = Relaxation("../input_files/airfoils.json")
    NACA_object.program(0)  
    time_1 = time.time()
    elapsed = time_1-time_0
    print("Program ran in ", elapsed, " seconds")