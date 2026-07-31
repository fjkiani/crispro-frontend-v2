import { clsx, type ClassValue } from "clsx"
import { twMerge } from "tailwind-merge"

/**
 * RES-E2E-F2: standard shadcn/ui `cn` helper — merges conditional class names
 * and resolves Tailwind conflicts. Required by the genomic-analysis/ui/*
 * components (button, card, input, select, table, tabs).
 */
export function cn(...inputs: ClassValue[]) {
  return twMerge(clsx(inputs))
}
