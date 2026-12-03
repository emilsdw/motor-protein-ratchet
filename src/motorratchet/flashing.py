import numpy as np
from scipy.special import erfc


#Defining all the functions used in exercise 3 and 4

#Calculates the probabilty moving to the right or left.
def probability(x,V,Np):
    probabilities = np.zeros((2,Np)) #Create empy array
    left, middle, right = V[(x-1) % len(V)], V[x % len(V)], V[(x+1) % len(V)]
    lowest = np.minimum(np.minimum(left, middle), right)
    left, middle, right = np.exp(lowest-left), np.exp(lowest-middle), np.exp(lowest-right)
    total = left + middle + right
    probabilities[0] = right / total
    probabilities[1] = left / total
    return probabilities

#Creates a random value and calculates the step of Np particles based on proabilties from the earlier mentioned function.
def step(position, V, Np):
    potential = probability(position, V, Np) #Calculates probabilties
    randomnumber = np.random.random(Np)  #Generate a  random number between 0,1 for each particle
    h = np.where(randomnumber < potential[0], 1, np.where(randomnumber > (1 - potential[1]), -1, 0)) #Uses the random number to determine if each particle moves left,right,stays still.
    return h


#Defines positions of particles in exercise 3b
def startpositions(positions,particles_per_position,fixedpos):
    for i in range(len(positions)):
        start_index = i * particles_per_position
        end_index = start_index + particles_per_position
        fixedpos[start_index:end_index] = positions[i]
    return fixedpos

#Implements given boundary condition. np.mod (modulo operation) ensure that particle is always in [0,199].
def correction(fixedpos):
    return np.mod(fixedpos,200)

#Calculates particle current as given by the equation (10) in assignment text.
def particle_current(n_pluss,n_minus,Np):
    return (n_pluss-n_minus)/Np

#Calculates sawtooth potential V1 given by equation (9) in the assignment text.
def V1(x,alpha,Nx, Betak):
    # One-sided limits on the discrete lattice; the minimum stays at site zero.
    if alpha == 0:
        site = np.mod(x, Nx)
        return np.where(site == 0, 0, Betak * (1 - site/Nx))
    if alpha == 1:
        return Betak * np.mod(x, Nx) / Nx
    x_mod = np.mod(x + (1 - alpha) * Nx, Nx) - (1 - alpha) * Nx #Ensures periodicty and that x is always in the given intervall of function
    return np.where((x_mod > 0) & (x_mod <= alpha * Nx),Betak * x_mod / (alpha * Nx),-Betak * x_mod / ((1 - alpha) * Nx)) #Return of array with output with correct condition based on x_mod

#As the magnitude of V2 does not matter, we will not be defining it as a function, but rather use np.ones, as we deem it more efficient.

#Simulates particle movement, and saves absolute value at the end of each cycle
def abs_endposition_per_cycle(cycles,absolutepos,fixedpos,endofcyclepos,V1,V2,Tp,Np):
    for i in range(cycles):
        for j in range(Tp): #Run trogh first part of cycle with V2
            fixedpos = correction(fixedpos) #correct pos
            movement = step(fixedpos,V2,Np) #Calculate movement
            fixedpos += movement #Add movement to fixed position (corrected), and absolute position.
            absolutepos += movement
        for j in range(Tp): #Run trogh second part of cycle with V1
            fixedpos = correction(fixedpos)
            movement = step(fixedpos,V1,Np)
            fixedpos += movement
            absolutepos += movement
        endofcyclepos[:, i] = absolutepos #Register end position at the end of each cycle in a matrix, to ensure that function runs with multiple particles.
    return endofcyclepos

#Simulates similiarly to abs_endposition_per_cycle, but calculates movement per Timestep and calculates particle current average per cycle.
def particle_current_avg_cycles(cycles,fixedpos,V1,V2,Tp,Np):
    pc_vec = np.zeros(2*Tp) #Empty arrays for later use
    pc_vec_avg = np.zeros(cycles)
    for i in range(cycles):
        for j in range(Tp):
            fixedpos = correction(fixedpos)
            movement = step(fixedpos,V2,Np)
            fixedpos += movement
            n_minus = np.sum(movement == -1) #Determines how many particle move left and right
            n_pluss = np.sum(movement == 1)
            pc_vec[j] = particle_current(n_pluss,n_minus,Np) #calculates partilce current
        for j in range(Tp, 2*Tp):
            fixedpos = correction(fixedpos)
            movement = step(fixedpos,V1,Np)
            fixedpos += movement
            n_minus = np.sum(movement == -1)
            n_pluss = np.sum(movement == 1)
            pc_vec[j] = particle_current(n_pluss,n_minus,Np)
        pc_vec_avg[i] = np.sum(pc_vec)/(2*Tp) #Calculates particle current average
    return pc_vec_avg


#Same smiluation as particle_current_avg_cycles, but only over one cycle
def particle_current_avg(fixedpos,V1,V2,Tp,Np):
    pc_vec = np.zeros(2*Tp)
    for j in range(Tp):
        fixedpos = correction(fixedpos)
        movement = step(fixedpos,V2,Np)
        fixedpos += movement
        n_minus = np.sum(movement == -1)
        n_pluss = np.sum(movement == 1)
        pc_vec[j] = particle_current(n_pluss,n_minus,Np)
    for j in range(Tp, 2*Tp):
        fixedpos = correction(fixedpos)
        movement = step(fixedpos,V1,Np)
        fixedpos += movement
        n_minus = np.sum(movement == -1)
        n_pluss = np.sum(movement == 1)
        pc_vec[j] = particle_current(n_pluss,n_minus,Np)
    pc_vec_avg = np.sum(pc_vec)/(2*Tp)
    return pc_vec_avg


#Finds the minima of the potential V1
def find_minima_V1(alpha, Nx):
    minima1 = 0
    minima2 = Nx
    return minima1, minima2

#Uses find_minima_V1 to place half of the particles in the first and the secound minima of V1, used in 3c,3d and exercise 4
def initialize_positions(Np,alpha,Nx):
    minima1,minima2 = find_minima_V1(alpha,Nx)
    positions = np.zeros(Np,dtype=int)
    half_Np = Np // 2
    positions[:half_Np] = minima1
    positions[half_Np:] = minima2
    return positions

#Analytic function of average particle current as formulated by equation (15) in assigment text for exercise 4. erfc is the complimentary error function from the scipy.special library.
def particle_current_anal(alpha,Tp,Nx):
    return Nx/(4*Tp) * (erfc(alpha * Nx/2 * np.sqrt(3/Tp)) - erfc((1-alpha)*Nx/2 * np.sqrt(3/Tp)))
