import sqlite3
import os

DATABASE_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'database.db')

def remove_compounds_by_formula(formulas):
    if not os.path.exists(DATABASE_PATH):
        print(f"Error: Database file not found at {DATABASE_PATH}")
        return

    conn = None
    try:
        conn = sqlite3.connect(DATABASE_PATH)
        cursor = conn.cursor()
        
        total_deleted = 0
        for formula in formulas:
            cursor.execute("DELETE FROM compounds WHERE molecular_formula = ?", (formula,))
            deleted_rows = cursor.rowcount
            total_deleted += deleted_rows
            if deleted_rows > 0:
                print(f"Successfully deleted {deleted_rows} compound(s) with formula: {formula}")
        
        if total_deleted == 0:
            print("No compounds found with the specified formulas.")
        
        conn.commit()

    except sqlite3.Error as e:
        print(f"A database error occurred: {e}")
        if conn:
            conn.rollback()
    finally:
        if conn:
            conn.close()

if __name__ == "__main__":
    formulas_to_remove = ["C105H202N32O24", "C143H230N42O37S7"]
    remove_compounds_by_formula(formulas_to_remove)
