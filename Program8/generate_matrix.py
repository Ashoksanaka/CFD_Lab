import random
import sys

def generate_linear_system():
    # Check for command line argument
    if len(sys.argv) > 1:
        # Use command line argument for number of equations and generate tri-diagonal matrix
        n = int(sys.argv[1])
        with open("coefficients.txt", "w") as f:
            f.write(str(n) + "\n")
            for i in range(n):
                coefficients = [0.0] * (n + 1)
                # Main diagonal
                coefficients[i] = round(random.uniform(-100, 100), 2)
                # Sub-diagonal
                if i > 0:
                    coefficients[i - 1] = round(random.uniform(-100, 100), 2)
                # Super-diagonal
                if i < n - 1:
                    coefficients[i + 1] = round(random.uniform(-100, 100), 2)
                # Constant term
                coefficients[n] = round(random.uniform(-100, 100), 2)
                line = ",".join(map(str, coefficients))
                f.write(line + "\n")
        print("Tri-diagonal system of equations saved to 'coefficients.txt'.")
    else:
        # Take user input for number of equations
        n = int(input("Enter the number of equations: "))
        
        # Open file to save output
        with open("coefficients.txt", "w") as f:
            # Write the number of equations in the first line
            f.write(str(n) + "\n")
            
            for _ in range(n):
                # Generate n coefficients + 1 constant term
                coefficients = [round(random.uniform(-100, 100), 2) for _ in range(n + 1)]
                
                # Convert list to comma-separated string
                line = ",".join(map(str, coefficients))
                
                # Write to file
                f.write(line + "\n")
        
        print("System of equations saved to 'coefficients.txt'.")

# Run the function
generate_linear_system()
